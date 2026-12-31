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
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::hash::{Hash, Hasher};
use std::sync::Arc;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::Seq;
use treetime_utils::cast::usize_to_u64;
use treetime_utils::sync::random::get_random_number_generator;

const SEED_MIX: u64 = 0x9E37_79B9_7F4A_7C15;

/// Deterministic 128-bit fingerprint of a local rebuild subproblem, used to skip balls whose
/// boundary queries and current cost are identical to an already-converged attempt in a prior round.
pub(crate) type BallSignature = (u64, u64);

pub(crate) fn rebuild_round(
  mat: &mut Mat,
  queries: &[Query],
  params: &RebuildParams,
  converged_balls: &mut BTreeSet<BallSignature>,
  phase: &Phase<'_>,
) -> Result<RebuildStats, Report> {
  let mut stats = RebuildStats::default();
  let reference = mat.reference().clone();
  let mut scratch_frame = Arc::new(reference.clone());
  let centers = mat.preorder();
  for (done, &center) in centers.iter().enumerate() {
    phase.step(done, centers.len())?;
    rebuild_at_with_frame(
      mat,
      queries,
      &reference,
      &mut scratch_frame,
      params,
      center,
      Some(converged_balls),
      phase.cancel(),
      &mut stats,
    )?;
  }
  Ok(stats)
}

#[cfg(test)]
pub(crate) fn rebuild_at(
  mat: &mut Mat,
  queries: &[Query],
  reference: &Seq,
  params: &RebuildParams,
  center: GraphNodeKey,
  cancel: &dyn Cancel,
  stats: &mut RebuildStats,
) -> Result<(), Report> {
  let mut scratch_frame = Arc::new(reference.clone());
  rebuild_at_with_frame(
    mat,
    queries,
    reference,
    &mut scratch_frame,
    params,
    center,
    None,
    cancel,
    stats,
  )
}

#[expect(clippy::too_many_arguments, reason = "reuses one scratch reference frame across all balls")]
fn rebuild_at_with_frame(
  mat: &mut Mat,
  queries: &[Query],
  reference: &Seq,
  scratch_frame: &mut Arc<Seq>,
  params: &RebuildParams,
  center: GraphNodeKey,
  converged_balls: Option<&mut BTreeSet<BallSignature>>,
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
  let before = ball.cost(mat);
  let top_state = mat.node_state(ball.top);
  {
    let frame_mut = Arc::make_mut(scratch_frame);
    for &(pos, state) in &top_state {
      frame_mut[pos] = state;
    }
  }
  let local_queries = build_local_queries(mat, &ball, &top_state, scratch_frame, queries);
  let signature = local_problem_signature(before, &local_queries, scratch_frame);
  if converged_balls.as_deref().is_some_and(|cache| cache.contains(&signature)) {
    restore_frame(scratch_frame, &top_state, reference);
    return Ok(());
  }
  stats.tried += 1;
  let local = best_local_tree(&local_queries, scratch_frame, params, signature.0, cancel)?;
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
  } else if let Some(cache) = converged_balls {
    cache.insert(signature);
  }
  drop(local);
  restore_frame(scratch_frame, &top_state, reference);
  Ok(())
}

fn restore_frame(scratch_frame: &mut Arc<Seq>, top_state: &[(usize, treetime_primitives::AsciiChar)], reference: &Seq) {
  let frame_mut = Arc::make_mut(scratch_frame);
  for &(pos, _) in top_state {
    frame_mut[pos] = reference[pos];
  }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct RebuildStats {
  pub(crate) tried: usize,
  pub(crate) improved: usize,
  pub(crate) gain: usize,
  pub(crate) too_large: usize,
}

fn build_local_queries(
  mat: &Mat,
  ball: &Ball,
  top_state: &[(usize, treetime_primitives::AsciiChar)],
  frame: &Seq,
  queries: &[Query],
) -> Vec<Query> {
  let changed = top_state.iter().map(|&(pos, _)| pos).collect_vec();
  ball
    .leaves
    .iter()
    .map(|&leaf| {
      mat.sample_of(leaf).map_or_else(
        || {
          let state = mat.node_state(leaf);
          Query::from_state_and_sets(
            &mat.relative_state(&state, top_state),
            &mat.plurality_sets(leaf, &state),
            frame,
          )
        },
        |sample| {
          let mut query = queries[sample].clone();
          query.rebase(mat.reference(), frame, &changed);
          query
        },
      )
    })
    .collect_vec()
}

fn local_problem_signature(before: usize, local_queries: &[Query], frame: &Seq) -> BallSignature {
  let mut hasher = PairHasher::new();
  before.hash(&mut hasher);
  local_queries.len().hash(&mut hasher);
  for query in local_queries {
    query.entries().len().hash(&mut hasher);
    for &(pos, states) in query.entries() {
      pos.hash(&mut hasher);
      states.hash(&mut hasher);
      frame[pos].inner().hash(&mut hasher);
    }
    query.missing().hash(&mut hasher);
  }
  hasher.finish_pair()
}

struct PairHasher(u64, u64);

impl PairHasher {
  const fn new() -> Self {
    Self(0x243F_6A88_85A3_08D3, 0x1319_8A2E_0370_7344)
  }

  fn mix(&mut self, value: u64) {
    self.0 = (self.0 ^ value).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    self.0 ^= self.0 >> 30;
    self.1 = (self.1 ^ value.rotate_left(17)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    self.1 ^= self.1 >> 27;
  }

  const fn finish_pair(&self) -> BallSignature {
    (self.0, self.1)
  }
}

impl Hasher for PairHasher {
  fn finish(&self) -> u64 {
    self.0 ^ self.1
  }

  fn write(&mut self, bytes: &[u8]) {
    for &byte in bytes {
      self.mix(u64::from(byte));
    }
  }

  fn write_u8(&mut self, i: u8) {
    self.mix(u64::from(i));
  }

  fn write_u64(&mut self, i: u64) {
    self.mix(i);
  }

  fn write_usize(&mut self, i: usize) {
    self.mix(usize_to_u64(i));
  }

  fn write_u128(&mut self, i: u128) {
    self.mix(u64::try_from(i & u128::from(u64::MAX)).unwrap_or(0));
    self.mix(u64::try_from(i >> 64).unwrap_or(0));
  }
}

fn best_local_tree(
  local_queries: &[Query],
  frame: &Arc<Seq>,
  rebuild: &RebuildParams,
  ball_seed: u64,
  cancel: &dyn Cancel,
) -> Result<Mat, Report> {
  let phase = Phase::silent(cancel);
  let mut rng = get_random_number_generator(rebuild.seed ^ ball_seed.wrapping_mul(SEED_MIX));
  let mut order = (0..local_queries.len()).collect_vec();
  let mut starts = vec![];
  for attempt in 0..rebuild.orders.max(1) {
    if attempt > 0 {
      order.shuffle(&mut rng);
    }
    let mut local = Mat::new(Arc::clone(frame));
    place_samples(
      &mut local,
      local_queries,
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
      spr_round(&mut local, local_queries, &phase)?;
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RebuildParams {
  pub(crate) radius: usize,
  pub(crate) max_leaves: usize,
  pub(crate) orders: usize,
  pub(crate) seed: u64,
}
