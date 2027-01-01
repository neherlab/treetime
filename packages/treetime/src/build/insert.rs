use crate::build::costs::ProfiledCosts;
use crate::build::mat::Mat;
use crate::build::placement::{Target, shared_positions};
use crate::build::query::Query;
use crate::make_internal_report;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::AsciiChar;

/// Computes the exact attachment state and new edge substitutions that `insert` would create at
/// `target`, without mutating `mat`. Used by SPR to evaluate internal-node `restate` deltas before
/// committing an edit.
pub(crate) fn preview_attach_state(
  mat: &Mat,
  query: &Query,
  target: Target,
  costs: &ProfiledCosts,
) -> Result<Vec<(usize, AsciiChar)>, Report> {
  let mut state = match target {
    Target::Node(node) => mat.node_state(node),
    Target::Edge(edge) => {
      let (parent, child) = mat.edge_endpoints(edge);
      let subs = mat.edge_subs(edge);
      let upper = shared_positions(subs, query, mat.reference());
      if upper.is_empty() {
        mat.node_state(parent)
      } else if upper.len() == subs.len() && !mat.is_leaf(child) {
        mat.node_state(child)
      } else {
        let mut s = mat.node_state(parent);
        let upper_subs = subs.iter().filter(|sub| upper.binary_search(&sub.pos()).is_ok());
        mat.apply_subs(&mut s, upper_subs);
        s
      }
    },
  };
  let subs = mat.subs_to_query(&state, query, costs)?;
  mat.apply_subs(&mut state, &subs);
  Ok(state)
}

pub(crate) fn insert(
  mat: &mut Mat,
  query: &Query,
  target: Target,
  insertee: Insertee,
  costs: &ProfiledCosts,
) -> Result<Inserted, Report> {
  let (attached_to, touched, state, split_delta_score) = match target {
    Target::Node(node) => (node, smallvec![node], mat.node_state(node), 0_i64),
    Target::Edge(edge) => {
      let (parent, child) = mat.edge_endpoints(edge);
      let subs = mat.edge_subs(edge);
      let upper = shared_positions(subs, query, mat.reference());
      if upper.is_empty() {
        (parent, smallvec![parent], mat.node_state(parent), 0_i64)
      } else if upper.len() == subs.len() && !mat.is_leaf(child) {
        (child, smallvec![child], mat.node_state(child), 0_i64)
      } else {
        let split_delta = costs.split_cost(subs.len(), upper.len());
        let mut state = mat.node_state(parent);
        let upper_subs = subs.iter().filter(|sub| upper.binary_search(&sub.pos()).is_ok());
        mat.apply_subs(&mut state, upper_subs);
        let node = mat.split_edge(edge, &upper)?;
        (node, smallvec![parent, node, child], state, split_delta)
      }
    },
  };
  if mat.is_leaf(attached_to) {
    return Err(make_internal_report!(
      "Cannot attach below the sample leaf {attached_to}"
    ));
  }
  let subs: Vec<Sub> = mat.subs_to_query(&state, query, costs)?;
  let cost = subs.len();
  let delta_score = costs.edge_cost(&subs).saturating_add(split_delta_score);
  match insertee {
    Insertee::Sample(sample) => {
      mat.add_sample(attached_to, subs, sample)?;
    },
    Insertee::Subtree(subtree) => mat.attach(attached_to, subtree, subs)?,
  }
  Ok(Inserted {
    attached_to,
    touched,
    cost,
    score: delta_score,
  })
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
