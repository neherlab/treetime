use crate::build::costs::ProfiledCosts;
use crate::build::mat::Mat;
use crate::build::placement::{Target, shared_positions};
use crate::build::query::Query;
use crate::make_internal_report;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::AsciiChar;

enum AttachmentSite {
  Node(GraphNodeKey),
  SplitEdge {
    edge: GraphEdgeKey,
    parent: GraphNodeKey,
    child: GraphNodeKey,
    upper: Vec<usize>,
  },
}

/// Precomputed attachment decision and edits for a winning placement, so SPR can preview the
/// resulting subtree state and commit the exact same edits on acceptance without recomputing
/// shared positions, attachment state, pendant substitutions, or edge-split costs.
pub(crate) struct PreparedAttachment {
  site: AttachmentSite,
  attach_state: Vec<(usize, AsciiChar)>,
  subs: Vec<Sub>,
  score: i64,
}

impl PreparedAttachment {
  pub(crate) fn plan(mat: &Mat, query: &Query, target: Target, costs: &ProfiledCosts) -> Result<Self, Report> {
    let (site, attach_state, split_delta_score) = match target {
      Target::Node(node) => (AttachmentSite::Node(node), mat.node_state(node), 0_i64),
      Target::Edge(edge) => {
        let (parent, child) = mat.edge_endpoints(edge);
        let subs = mat.edge_subs(edge);
        let upper = shared_positions(subs, query, mat.reference());
        if upper.is_empty() {
          (AttachmentSite::Node(parent), mat.node_state(parent), 0_i64)
        } else if upper.len() == subs.len() && !mat.is_leaf(child) {
          (AttachmentSite::Node(child), mat.node_state(child), 0_i64)
        } else {
          let split_delta = costs.split_cost(subs.len(), upper.len());
          let mut state = mat.node_state(parent);
          let upper_subs = subs.iter().filter(|sub| upper.binary_search(&sub.pos()).is_ok());
          mat.apply_subs(&mut state, upper_subs);
          (
            AttachmentSite::SplitEdge {
              edge,
              parent,
              child,
              upper,
            },
            state,
            split_delta,
          )
        }
      },
    };
    if let AttachmentSite::Node(node) = site
      && mat.is_leaf(node)
    {
      return Err(make_internal_report!(
        "Cannot attach below the sample leaf {node}"
      ));
    }
    let subs: Vec<Sub> = mat.subs_to_query(&attach_state, query, costs)?;
    let score = costs.edge_cost(&subs).saturating_add(split_delta_score);
    Ok(Self {
      site,
      attach_state,
      subs,
      score,
    })
  }

  /// Preview the exact sparse state that the attached node will have after committing this plan.
  pub(crate) fn preview_subtree_state(&self, mat: &Mat) -> Vec<(usize, AsciiChar)> {
    let mut state = self.attach_state.clone();
    mat.apply_subs(&mut state, &self.subs);
    state
  }

  /// Apply the planned node/edge attachment and pendant edits to `mat`.
  pub(crate) fn apply(self, mat: &mut Mat, insertee: Insertee) -> Result<Inserted, Report> {
    let (attached_to, touched) = match self.site {
      AttachmentSite::Node(node) => (node, smallvec![node]),
      AttachmentSite::SplitEdge {
        edge,
        parent,
        child,
        upper,
      } => {
        let node = mat.split_edge(edge, &upper)?;
        (node, smallvec![parent, node, child])
      },
    };
    let cost = self.subs.len();
    match insertee {
      Insertee::Sample(sample) => {
        mat.add_sample(attached_to, self.subs, sample)?;
      },
      Insertee::Subtree(subtree) => mat.attach(attached_to, subtree, self.subs)?,
    }
    Ok(Inserted {
      attached_to,
      touched,
      cost,
      score: self.score,
    })
  }
}

pub(crate) fn insert(
  mat: &mut Mat,
  query: &Query,
  target: Target,
  insertee: Insertee,
  costs: &ProfiledCosts,
) -> Result<Inserted, Report> {
  PreparedAttachment::plan(mat, query, target, costs)?.apply(mat, insertee)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Insertee {
  Sample(usize),
  Subtree(GraphNodeKey),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Inserted {
  pub(crate) attached_to: GraphNodeKey,
  pub(crate) touched: SmallVec<[GraphNodeKey; 3]>,
  pub(crate) cost: usize,
  pub(crate) score: i64,
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::costs::RateModel;
  use crate::build::counts::{ColumnAssignment, collect_mat_mutation_stats};
  use crate::progress::NoopProgress;
  use std::collections::BTreeMap;
  use treetime_graph::graph::Graph;
  use treetime_primitives::Seq;

  fn sub(reff: u8, pos: usize, qry: u8) -> Sub {
    Sub::new(
      AsciiChar::from_byte_unchecked(reff),
      pos,
      AsciiChar::from_byte_unchecked(qry),
    )
    .expect("valid sub")
  }

  fn fixture_mat() -> Result<(Mat, GraphNodeKey, GraphEdgeKey, GraphEdgeKey, Alphabet), Report> {
    // root --(0:C, 1:C)--> internal --(2:G, 3:G)--> leaf0
    //                      internal --(4:T)-------> leaf1
    let alphabet = Alphabet::default();
    let mut graph = Graph::new();
    let root = graph.add_node();
    let internal = graph.add_node();
    let leaf0 = graph.add_node();
    let leaf1 = graph.add_node();
    let e_int = graph.add_edge(root, internal)?;
    let e_leaf0 = graph.add_edge(internal, leaf0)?;
    let e_leaf1 = graph.add_edge(internal, leaf1)?;
    let max_e = [e_int, e_leaf0, e_leaf1]
      .into_iter()
      .map(GraphEdgeKey::as_usize)
      .max()
      .unwrap_or(0);
    let mut subs = vec![Vec::new(); max_e + 1];
    subs[e_int.as_usize()] = vec![sub(b'A', 0, b'C'), sub(b'A', 1, b'C')];
    subs[e_leaf0.as_usize()] = vec![sub(b'A', 2, b'G'), sub(b'A', 3, b'G')];
    subs[e_leaf1.as_usize()] = vec![sub(b'A', 4, b'T')];
    let samples = BTreeMap::from([(leaf0, 0), (leaf1, 1)]);
    let reference = Seq::try_from_str("AAAAAAAAAA")?;
    let mat = Mat::from_parts(graph, root, reference, subs, samples);
    Ok((mat, internal, e_int, e_leaf0, alphabet))
  }

  fn profiled_costs(mat: &Mat, alphabet: &Alphabet) -> Result<ProfiledCosts, Report> {
    let assign = ColumnAssignment::whole(mat.reference().len());
    let stats = collect_mat_mutation_stats(mat, alphabet, &assign, None)?;
    ProfiledCosts::compile(&stats, alphabet, &assign, None, RateModel::Directed, 1, &NoopProgress)
  }

  #[test]
  fn preview_matches_committed_state_and_score_across_all_attachment_modes() -> Result<(), Report> {
    let (base_mat, internal, e_int, e_leaf0, alphabet) = fixture_mat()?;
    let uniform = ProfiledCosts::uniform();
    let profiled = profiled_costs(&base_mat, &alphabet)?;

    // Cover: direct node, edge with 0 shared (attach to parent), edge with all shared to internal
    // (attach to child), edge with partial shared (split), edge with all shared above leaf
    // (special split above leaf), plus IUPAC ambiguity (R=A/G, Y=C/T) and missing data (N/-).
    let cases = [
      ("direct_node_with_ambig_and_missing", Target::Node(internal), "CCAR-NAAAT", 1_usize),
      ("edge_zero_shared_to_parent", Target::Edge(e_int), "AAAAN-AAAT", 1_usize),
      ("edge_all_shared_internal_child", Target::Edge(e_int), "CCARAA-AAT", 1_usize),
      ("edge_partial_split_internal", Target::Edge(e_int), "CAATN-AAAT", 3_usize),
      ("edge_all_shared_above_leaf_splits", Target::Edge(e_leaf0), "CCGG-NAAAT", 3_usize),
      ("edge_partial_split_above_leaf", Target::Edge(e_leaf0), "CCGR-NAAYT", 3_usize),
    ];

    for costs in [&uniform, &profiled] {
      for (label, target, seq_str, expected_touched_len) in cases {
        let mut mat = base_mat.clone();
        let before_score = costs.tree_score(&mat);
        let before_pars = mat.parsimony();
        let seq = Seq::try_from_str(seq_str)?;
        let query = Query::from_seq(&seq, mat.reference(), &alphabet);

        let plan = PreparedAttachment::plan(&mat, &query, target, costs)?;
        let preview = plan.preview_subtree_state(&mat);

        let inserted = plan.apply(&mut mat, Insertee::Sample(99))?;
        let new_leaf = mat
          .children(inserted.attached_to)
          .find_map(|(child, _)| (mat.sample_of(child) == Some(99)).then_some(child))
          .expect("inserted sample leaf");
        let committed_state = mat.node_state(new_leaf);
        assert_eq!(preview, committed_state, "preview vs committed mismatch in {label}");
        assert_eq!(inserted.touched.len(), expected_touched_len, "touched count mismatch in {label}");

        let after_score = costs.tree_score(&mat);
        let after_pars = mat.parsimony();
        assert_eq!(
          after_score - before_score,
          inserted.score,
          "whole-tree score delta mismatch in {label}"
        );
        assert_eq!(
          after_pars - before_pars,
          inserted.cost,
          "whole-tree parsimony delta mismatch in {label}"
        );
      }
    }
    Ok(())
  }
}
