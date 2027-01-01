use crate::build::costs::ProfiledCosts;
use crate::build::insert::{Insertee, insert, preview_attach_state};
use crate::build::mat::Mat;
use crate::build::monitor::Phase;
use crate::build::placement::{Target, place_exhaustive};
use crate::build::query::Query;
use crate::make_internal_report;
use eyre::Report;
use std::borrow::Cow;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::Seq;

pub(crate) fn spr_round(
  mat: &mut Mat,
  queries: &[Query],
  costs: &ProfiledCosts,
  phase: &Phase<'_>,
) -> Result<SprStats, Report> {
  let mut stats = SprStats::default();
  let reference = mat.reference().clone();
  let nodes = mat.preorder();
  for (done, &node) in nodes.iter().rev().enumerate() {
    phase.step(done, nodes.len())?;
    spr_move(mat, queries, &reference, node, costs, &mut stats)?;
  }
  Ok(stats)
}

pub(crate) fn spr_move(
  mat: &mut Mat,
  queries: &[Query],
  reference: &Seq,
  node: GraphNodeKey,
  costs: &ProfiledCosts,
  stats: &mut SprStats,
) -> Result<(), Report> {
  if !mat.has_node(node) {
    return Ok(());
  }
  let Some((parent, _)) = mat.parent(node) else {
    return Ok(());
  };
  if parent == mat.root() && mat.n_children(parent) == 1 {
    return Ok(());
  }
  let allows = |sample: usize, pos: usize, state| {
    queries[sample]
      .states(pos, reference)
      .is_none_or(|states| states.contains(state))
  };
  let is_leaf = mat.sample_of(node).is_some();
  let old_state = mat.node_state(node);
  let query = match mat.sample_of(node) {
    Some(sample) => Cow::Borrowed(&queries[sample]),
    None => Cow::Owned(Query::from_state_and_sets(
      &old_state,
      &mat.plurality_sets(node, &old_state),
      mat.reference(),
    )),
  };

  let before_parsimony = mat.parsimony();
  let undo = mat.detach_with_undo(node, costs)?;
  let detached_parsimony = mat.parsimony();
  let prefer = match undo.reattach_hint {
    [Some(_), Some(child)] => mat.parent(child).map(|(_, merged)| Target::Edge(merged)),
    [Some(parent), None] => Some(Target::Node(parent)),
    _ => None,
  };
  let placement = place_exhaustive(mat, &query, prefer, costs)?;

  stats.tried += 1;
  if placement.n_best > 1 {
    stats.tied += 1;
    stats.tied_targets += placement.n_best;
  }
  stats.visited += placement.visited;

  // Compute exact total `(delta_score, delta_parsimony)` across detach, attachment (including any
  // edge split), and internal-node child restating before committing the move.
  let (restate_delta_score, restate_delta_parsimony) = if is_leaf {
    (0_i64, 0_isize)
  } else {
    let new_state = preview_attach_state(mat, &query, placement.target, costs)?;
    mat.simulated_restate_delta(node, &old_state, &new_state, &allows, costs)?
  };

  let total_delta_score = undo
    .delta_score
    .saturating_add(placement.score)
    .saturating_add(restate_delta_score);
  let detach_plus_place_parsimony =
    isize::try_from(detached_parsimony.saturating_add(placement.cost)).unwrap_or(isize::MAX)
      - isize::try_from(before_parsimony).unwrap_or(isize::MAX);
  let total_delta_parsimony = detach_plus_place_parsimony + restate_delta_parsimony;

  // Only accept edits that strictly improve `(tree_score, parsimony)`. Non-improving moves are
  // rolled back cleanly without splitting or restating edges.
  let strictly_improved = total_delta_score < 0 || (total_delta_score == 0 && total_delta_parsimony < 0);
  if !strictly_improved {
    mat.restore_detach(node, undo)?;
    return Ok(());
  }

  mat.commit_detach(undo)?;
  let inserted = insert(mat, &query, placement.target, Insertee::Subtree(node), costs)?;
  if !is_leaf {
    mat.restate(node, &old_state, allows)?;
  }
  if inserted.cost != placement.cost || inserted.score != placement.score {
    return Err(make_internal_report!(
      "SPR of node {node}: the placement scored ({}, {}) but its insertion below {} cost ({}, {})",
      placement.score,
      placement.cost,
      inserted.attached_to,
      inserted.score,
      inserted.cost
    ));
  }

  stats.moves += 1;
  stats.score_gain = stats.score_gain.saturating_add(total_delta_score.saturating_neg());
  let after_parsimony = mat.parsimony();
  if after_parsimony < before_parsimony {
    stats.gain += before_parsimony - after_parsimony;
  } else if costs.is_uniform() && after_parsimony > before_parsimony {
    return Err(make_internal_report!(
      "SPR of node {node} raised the parsimony score from {before_parsimony} to {after_parsimony}"
    ));
  }
  Ok(())
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct SprStats {
  pub(crate) tried: usize,
  pub(crate) moves: usize,
  pub(crate) gain: usize,
  pub(crate) score_gain: i64,
  pub(crate) tied: usize,
  pub(crate) tied_targets: usize,
  pub(crate) visited: usize,
  pub(crate) parsimony_before: usize,
  pub(crate) parsimony_after: usize,
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::costs::ProfiledCosts;
  use crate::cancel::NoopCancel;
  use crate::seq::mutation::Sub;
  use std::collections::BTreeMap;
  use treetime_graph::graph::Graph;
  use treetime_primitives::{AsciiChar, Seq};

  fn sub(reff: u8, pos: usize, qry: u8) -> Sub {
    Sub::new(
      AsciiChar::from_byte_unchecked(reff),
      pos,
      AsciiChar::from_byte_unchecked(qry),
    )
    .expect("valid sub")
  }

  #[test]
  fn rejected_spr_moves_preserve_parent_identities_and_visit_every_eligible_subtree() -> Result<(), Report> {
    // Construct a fully resolved, uniquely optimal 8-leaf binary tree (every clade has unique
    // synapomorphies so every proposed SPR move is rejected).
    let alphabet = Alphabet::default();
    let mut graph = Graph::new();
    let root = graph.add_node();
    let l = graph.add_node();
    let r = graph.add_node();
    let ll = graph.add_node();
    let lr = graph.add_node();
    let rl = graph.add_node();
    let rr = graph.add_node();
    let tips = [
      graph.add_node(),
      graph.add_node(),
      graph.add_node(),
      graph.add_node(),
      graph.add_node(),
      graph.add_node(),
      graph.add_node(),
      graph.add_node(),
    ];
    let edges = [
      (root, l, vec![sub(b'A', 0, b'C'), sub(b'A', 1, b'C')]),
      (root, r, vec![sub(b'A', 2, b'C'), sub(b'A', 3, b'C')]),
      (l, ll, vec![sub(b'A', 4, b'C'), sub(b'A', 5, b'C')]),
      (l, lr, vec![sub(b'A', 6, b'C'), sub(b'A', 7, b'C')]),
      (r, rl, vec![sub(b'A', 8, b'C'), sub(b'A', 9, b'C')]),
      (r, rr, vec![sub(b'A', 10, b'C'), sub(b'A', 11, b'C')]),
      (ll, tips[0], vec![sub(b'A', 12, b'G')]),
      (ll, tips[1], vec![sub(b'A', 13, b'G')]),
      (lr, tips[2], vec![sub(b'A', 14, b'G')]),
      (lr, tips[3], vec![sub(b'A', 15, b'G')]),
      (rl, tips[4], vec![sub(b'A', 16, b'G')]),
      (rl, tips[5], vec![sub(b'A', 17, b'G')]),
      (rr, tips[6], vec![sub(b'A', 18, b'G')]),
      (rr, tips[7], vec![sub(b'A', 19, b'G')]),
    ];
    let mut subs = Vec::new();
    for (u, v, s) in edges {
      let e = graph.add_edge(u, v)?.as_usize();
      if subs.len() <= e {
        subs.resize_with(e + 1, Vec::new);
      }
      subs[e] = s;
    }
    let samples: BTreeMap<GraphNodeKey, usize> = tips.iter().enumerate().map(|(i, &k)| (k, i)).collect();
    let reference = Seq::try_from_str(&"A".repeat(20))?;
    let mut mat = Mat::from_parts(graph, root, reference.clone(), subs, samples);

    let tip_seqs: Vec<(String, Seq)> = tips
      .iter()
      .enumerate()
      .map(|(i, &tip)| {
        let mut s = reference.clone();
        for (pos, ch) in mat.node_state(tip) {
          s[pos] = ch;
        }
        (format!("t{i}"), s)
      })
      .collect();
    let queries: Vec<Query> = tip_seqs
      .iter()
      .map(|(_, s)| Query::from_seq(s, &reference, &alphabet))
      .collect();

    let original_preorder = mat.preorder();
    // Every non-root node (8 leaves + 6 non-root internal nodes = 14) is eligible.
    let expected_eligible = original_preorder.len() - 1;

    let stats = spr_round(&mut mat, &queries, &ProfiledCosts::uniform(), &Phase::silent(&NoopCancel))?;
    assert_eq!(stats.moves, 0, "perfect binary tree should reject all moves");
    assert_eq!(
      stats.tried, expected_eligible,
      "rejected moves must not invalidate parent node keys in the SPR traversal"
    );
    assert_eq!(
      mat.preorder(),
      original_preorder,
      "every original GraphNodeKey must survive rejected moves"
    );
    Ok(())
  }
}
