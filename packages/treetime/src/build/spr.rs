use crate::build::insert::{Insertee, insert};
use crate::build::mat::Mat;
use crate::build::placement::{Target, place_exhaustive};
use crate::build::query::Query;
use eyre::Report;
use std::borrow::Cow;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SprStats {
  pub tried: usize,
  pub moves: usize,
  pub gain: usize,
  pub tied: usize,
  pub tied_targets: usize,
  pub visited: usize,
  pub parsimony_before: usize,
  pub parsimony_after: usize,
}

/// Prunes and re-places every subtree once at its best placement, so the score never rises
pub(crate) fn spr_round(mat: &mut Mat, queries: &[Query]) -> Result<SprStats, Report> {
  let mut stats = SprStats::default();
  let reference = mat.reference().clone();
  let allows = |sample: usize, pos: usize, state| {
    queries[sample]
      .states(pos, &reference)
      .is_none_or(|states| states.contains(state))
  };
  for node in mat.preorder().into_iter().rev() {
    if !mat.has_node(node) {
      continue;
    }
    let Some((parent, _)) = mat.parent(node) else {
      continue;
    };
    if parent == mat.root() && mat.n_children(parent) == 1 {
      continue;
    }
    let old_state = mat.node_state(node);
    let query = match mat.sample_of(node) {
      Some(sample) => Cow::Borrowed(&queries[sample]),
      None => Cow::Owned(Query::from_state_and_sets(
        &old_state,
        &mat.plurality_sets(node, &old_state),
        mat.reference(),
      )),
    };
    let before = mat.parsimony();
    let detached = mat.detach(node)?;
    let prefer = match detached.reattach_hint {
      [Some(_), Some(child)] => mat.parent(child).map(|(_, merged)| Target::Edge(merged)),
      [Some(parent), None] => Some(Target::Node(parent)),
      _ => None,
    };
    let placement = place_exhaustive(mat, &query, prefer)?;
    let inserted = insert(mat, &query, placement.target, Insertee::Subtree(node))?;
    if mat.sample_of(node).is_none() {
      mat.restate(node, &old_state, allows)?;
    }
    if inserted.cost != placement.cost {
      return Err(crate::make_internal_report!(
        "SPR of node {node}: the placement scored {} but its insertion below {} costs {}",
        placement.cost,
        inserted.attached_to,
        inserted.cost
      ));
    }
    stats.tried += 1;
    if placement.n_best > 1 {
      stats.tied += 1;
      stats.tied_targets += placement.n_best;
    }
    stats.visited += placement.visited;
    let after = mat.parsimony();
    if after < before {
      stats.moves += 1;
      stats.gain += before - after;
    } else if after > before {
      return Err(crate::make_internal_report!(
        "SPR of node {node} raised the parsimony score from {before} to {after}"
      ));
    }
  }
  Ok(stats)
}
