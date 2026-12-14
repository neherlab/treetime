use crate::build::mat::Mat;
use crate::build::monitor::Phase;
use crate::build::pipeline::{BuildStats, place_samples};
use crate::build::query::Query;
use crate::build::spr::spr_round;
use crate::cancel::Cancel;
use crate::make_internal_report;
use eyre::Report;
use itertools::Itertools;
use maplit::btreemap;
use rand::seq::SliceRandom;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, VecDeque};
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::Seq;
use treetime_utils::cast::usize_to_u64;
use treetime_utils::sync::random::get_random_number_generator;

const SEED_MIX: u64 = 0x9E37_79B9_7F4A_7C15;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RebuildParams {
  pub(crate) radius: usize,
  pub(crate) max_leaves: usize,
  pub(crate) orders: usize,
  pub(crate) seed: u64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct RebuildStats {
  pub(crate) tried: usize,
  pub(crate) improved: usize,
  pub(crate) gain: usize,
  pub(crate) too_large: usize,
}

struct Ball {
  top: GraphNodeKey,
  members: Vec<GraphNodeKey>,
  leaves: Vec<GraphNodeKey>,
  interior: Vec<GraphNodeKey>,
}

impl Ball {
  fn around(mat: &Mat, center: GraphNodeKey, params: &RebuildParams) -> Option<Self> {
    let mut distance: BTreeMap<GraphNodeKey, usize> = btreemap! {center => 0};
    let mut queue = VecDeque::from([center]);
    while let Some(node) = queue.pop_front() {
      let next = distance[&node] + 1;
      if next > params.radius {
        continue;
      }
      for (neighbor, _) in mat.children(node).chain(mat.parent(node)) {
        if let Entry::Vacant(entry) = distance.entry(neighbor) {
          entry.insert(next);
          queue.push_back(neighbor);
        }
      }
      if distance.len() > params.max_leaves.saturating_mul(4) {
        return None;
      }
    }
    let top = *distance.keys().find(|&&node| {
      mat
        .parent(node)
        .is_none_or(|(parent, _)| !distance.contains_key(&parent))
    })?;
    let members = distance.keys().copied().filter(|&node| node != top).collect_vec();
    let (leaves, interior): (Vec<_>, Vec<_>) = members
      .iter()
      .partition(|&&node| mat.is_leaf(node) || distance[&node] == params.radius);
    (leaves.len() <= params.max_leaves).then_some(Self {
      top,
      members,
      leaves,
      interior,
    })
  }

  fn cost(&self, mat: &Mat) -> usize {
    self
      .members
      .iter()
      .filter_map(|&node| mat.parent(node))
      .map(|(_, edge)| mat.edge_subs(edge).len())
      .sum()
  }
}

pub(crate) fn rebuild_round(
  mat: &mut Mat,
  queries: &[Query],
  params: &RebuildParams,
  phase: &Phase<'_>,
) -> Result<RebuildStats, Report> {
  let mut stats = RebuildStats::default();
  let reference = mat.reference().clone();
  let centers = mat.preorder();
  for (done, &center) in centers.iter().enumerate() {
    phase.step(done, centers.len())?;
    rebuild_at(mat, queries, &reference, params, center, phase.cancel(), &mut stats)?;
  }
  Ok(stats)
}

/// Rebuild the subtree around `center`, with `queries` encoded against `reference`, the reference of `mat`
pub(crate) fn rebuild_at(
  mat: &mut Mat,
  queries: &[Query],
  reference: &Seq,
  params: &RebuildParams,
  center: GraphNodeKey,
  cancel: &dyn Cancel,
  stats: &mut RebuildStats,
) -> Result<(), Report> {
  if !mat.has_node(center) || mat.is_leaf(center) {
    return Ok(());
  }
  let Some(ball) = Ball::around(mat, center, params) else {
    stats.too_large += 1;
    return Ok(());
  };
  if ball.interior.is_empty() || ball.leaves.len() < 3 {
    return Ok(());
  }
  stats.tried += 1;
  let before = ball.cost(mat);
  let local = best_local_tree(mat, &ball, queries, params, center, cancel)?;
  if local.parsimony() < before {
    stats.improved += 1;
    stats.gain += before - local.parsimony();
    let old_states = ball
      .leaves
      .iter()
      .filter(|&&leaf| !mat.is_leaf(leaf))
      .map(|&leaf| (leaf, mat.node_state(leaf)))
      .collect_vec();
    mat.splice(ball.top, &ball.members, &ball.interior, &local, &ball.leaves)?;
    let allows = |sample: usize, pos: usize, state| {
      queries[sample]
        .states(pos, reference)
        .is_none_or(|states| states.contains(state))
    };
    for (leaf, old_state) in &old_states {
      mat.restate(*leaf, old_state, allows)?;
    }
  }
  Ok(())
}

fn best_local_tree(
  mat: &Mat,
  ball: &Ball,
  queries: &[Query],
  rebuild: &RebuildParams,
  center: GraphNodeKey,
  cancel: &dyn Cancel,
) -> Result<Mat, Report> {
  let top_state = mat.node_state(ball.top);
  let mut frame = mat.reference().clone();
  for &(pos, state) in &top_state {
    frame[pos] = state;
  }
  let changed = top_state.iter().map(|&(pos, _)| pos).collect_vec();
  let local_queries = ball
    .leaves
    .iter()
    .map(|&leaf| {
      mat.sample_of(leaf).map_or_else(
        || {
          let state = mat.node_state(leaf);
          Query::from_state_and_sets(
            &mat.relative_state(&state, &top_state),
            &mat.plurality_sets(leaf, &state),
            &frame,
          )
        },
        |sample| {
          let mut query = queries[sample].clone();
          query.rebase(mat.reference(), &frame, &changed);
          query
        },
      )
    })
    .collect_vec();
  let phase = Phase::silent(cancel);
  let mut rng = get_random_number_generator(rebuild.seed ^ usize_to_u64(center.as_usize()).wrapping_mul(SEED_MIX));
  let mut order = (0..local_queries.len()).collect_vec();
  let mut starts = vec![];
  for attempt in 0..rebuild.orders.max(1) {
    if attempt > 0 {
      order.shuffle(&mut rng);
    }
    let mut local = Mat::new(frame.clone());
    place_samples(
      &mut local,
      &local_queries,
      &order,
      1,
      &phase,
      &mut BuildStats::default(),
    )?;
    starts.push(local);
  }
  let mut best: Option<Mat> = None;
  for mut local in starts {
    loop {
      let before = local.parsimony();
      spr_round(&mut local, &local_queries, &phase)?;
      if local.parsimony() >= before {
        break;
      }
    }
    if best.as_ref().is_none_or(|best| local.parsimony() < best.parsimony()) {
      best = Some(local);
    }
  }
  best.ok_or_else(|| make_internal_report!("Local rebuild produced no tree"))
}
