use crate::build::costs::ProfiledCosts;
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
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::cast::usize_to_u64;
use treetime_utils::sync::random::get_random_number_generator;

const SEED_MIX: u64 = 0x9E37_79B9_7F4A_7C15;

/// Deterministic 128-bit fingerprint of a local rebuild subproblem, including the active cost-table
/// generation so cached results are strictly isolated across layouts and cost tables.
pub(crate) type BallSignature = (u64, u64);

pub(crate) fn rebuild_round(
  mat: &mut Mat,
  queries: &[Query],
  params: &RebuildParams,
  costs: &ProfiledCosts,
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
      costs,
      center,
      Some(converged_balls),
      phase.cancel(),
      &mut stats,
    )?;
  }
  Ok(stats)
}

#[cfg(test)]
#[expect(clippy::too_many_arguments, reason = "test helper mirrors rebuild_at_with_frame")]
pub(crate) fn rebuild_at(
  mat: &mut Mat,
  queries: &[Query],
  reference: &Seq,
  params: &RebuildParams,
  costs: &ProfiledCosts,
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
    costs,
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
  costs: &ProfiledCosts,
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
  let (before_score, before_parsimony) = ball.score(mat, costs);
  let top_state = mat.node_state(ball.top);
  {
    let frame_mut = Arc::make_mut(scratch_frame);
    for &(pos, state) in &top_state {
      frame_mut[pos] = state;
    }
  }
  let local_queries = build_local_queries(mat, &ball, &top_state, scratch_frame, queries);
  let ball_seed = local_geometry_seed(&local_queries, scratch_frame);
  let signature = local_problem_signature(
    mat,
    &ball.leaves,
    before_score,
    before_parsimony,
    costs.generation(),
    &local_queries,
    scratch_frame,
  );
  if converged_balls.as_deref().is_some_and(|cache| cache.contains(&signature)) {
    restore_frame(scratch_frame, &top_state, reference);
    return Ok(());
  }
  stats.tried += 1;
  let local = best_local_tree(&local_queries, scratch_frame, params, ball_seed, costs, cancel)?;
  let local_score = costs.tree_score(&local);
  let local_parsimony = local.parsimony();

  let allows = |sample: usize, pos: usize, state| {
    queries[sample]
      .states(pos, reference)
      .is_none_or(|states| states.contains(state))
  };

  // Account for exact boundary restating on non-sample boundary leaves before accepting the splice.
  let old_states = ball
    .leaves
    .iter()
    .enumerate()
    .filter(|&(_, &leaf)| !mat.is_leaf(leaf))
    .map(|(index, &leaf)| (index, leaf, mat.node_state(leaf)))
    .collect_vec();

  let mut restate_delta_score = 0_i64;
  let mut restate_delta_parsimony = 0_isize;
  if !old_states.is_empty() {
    let local_leaf_by_index: BTreeMap<usize, GraphNodeKey> = local
      .samples()
      .iter()
      .map(|(&local_leaf, &index)| (index, local_leaf))
      .collect();
    for (index, leaf, old_state) in &old_states {
      let Some(&local_leaf) = local_leaf_by_index.get(index) else {
        continue;
      };
      let new_state = compose_with_top_state(mat, &top_state, &local.node_state(local_leaf));
      let (ds, dp) = mat.simulated_restate_delta(*leaf, old_state, &new_state, &allows, costs)?;
      restate_delta_score = restate_delta_score.saturating_add(ds);
      restate_delta_parsimony += dp;
    }
  }

  let total_delta_score = local_score
    .saturating_sub(before_score)
    .saturating_add(restate_delta_score);
  let total_delta_parsimony = (isize::try_from(local_parsimony).unwrap_or(isize::MAX)
    - isize::try_from(before_parsimony).unwrap_or(isize::MAX))
    + restate_delta_parsimony;

  let strictly_improved = total_delta_score < 0 || (total_delta_score == 0 && total_delta_parsimony < 0);
  if strictly_improved {
    stats.improved += 1;
    stats.score_gain = stats.score_gain.saturating_add(total_delta_score.saturating_neg());
    if total_delta_parsimony < 0 {
      stats.gain += usize::try_from(-total_delta_parsimony).unwrap_or(0);
    }
    mat.splice(ball.top, &ball.members, &ball.interior, &local, &ball.leaves)?;
    for (_, leaf, old_state) in &old_states {
      mat.restate(*leaf, old_state, allows)?;
    }
  } else if let Some(cache) = converged_balls {
    cache.insert(signature);
  }
  drop(local);
  restore_frame(scratch_frame, &top_state, reference);
  Ok(())
}

/// Composes `local_state` (relative to `top_state`) onto `top_state` (relative to `mat.reference()`),
/// returning the resulting sparse state relative to `mat.reference()`.
fn compose_with_top_state(
  mat: &Mat,
  top_state: &[(usize, AsciiChar)],
  local_state: &[(usize, AsciiChar)],
) -> Vec<(usize, AsciiChar)> {
  let reference = mat.reference();
  let mut state = top_state.to_vec();
  for &(pos, ch) in local_state {
    let idx = state.partition_point(|&(p, _)| p < pos);
    let present = state.get(idx).is_some_and(|&(p, _)| p == pos);
    let back_to_ref = ch == reference[pos];
    match (present, back_to_ref) {
      (true, true) => {
        state.remove(idx);
      },
      (true, false) => state[idx].1 = ch,
      (false, false) => state.insert(idx, (pos, ch)),
      (false, true) => {},
    }
  }
  state
}

fn restore_frame(scratch_frame: &mut Arc<Seq>, top_state: &[(usize, AsciiChar)], reference: &Seq) {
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
  pub(crate) score_gain: i64,
  pub(crate) too_large: usize,
}

fn build_local_queries(
  mat: &Mat,
  ball: &Ball,
  top_state: &[(usize, AsciiChar)],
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

/// Geometry-only seed independent of objective score scaling so RNG leaf order stays stable across
/// scoring modes.
fn local_geometry_seed(local_queries: &[Query], frame: &Seq) -> u64 {
  let mut hasher = PairHasher::new();
  hash_queries(&mut hasher, local_queries, frame);
  hasher.finish_pair().0
}

fn local_problem_signature(
  mat: &Mat,
  boundary_leaves: &[GraphNodeKey],
  before_score: i64,
  before_parsimony: usize,
  cost_generation: u64,
  local_queries: &[Query],
  frame: &Seq,
) -> BallSignature {
  let mut hasher = PairHasher::new();
  before_score.hash(&mut hasher);
  before_parsimony.hash(&mut hasher);
  cost_generation.hash(&mut hasher);
  hash_queries(&mut hasher, local_queries, frame);
  // Include the direct outgoing edge context of every non-sample boundary leaf so changes to
  // outside edges that affect `simulated_restate_delta` invalidate cached rejections.
  for &leaf in boundary_leaves {
    if mat.is_leaf(leaf) {
      0_u8.hash(&mut hasher);
      continue;
    }
    1_u8.hash(&mut hasher);
    let mut n_children = 0_usize;
    for (child, edge) in mat.children(leaf) {
      n_children += 1;
      mat.sample_of(child).hash(&mut hasher);
      let subs = mat.edge_subs(edge);
      subs.len().hash(&mut hasher);
      for sub in subs {
        sub.pos().hash(&mut hasher);
        sub.reff().inner().hash(&mut hasher);
        sub.qry().inner().hash(&mut hasher);
      }
    }
    n_children.hash(&mut hasher);
  }
  hasher.finish_pair()
}

fn hash_queries(hasher: &mut PairHasher, local_queries: &[Query], frame: &Seq) {
  local_queries.len().hash(hasher);
  for query in local_queries {
    query.entries().len().hash(hasher);
    for &(pos, states) in query.entries() {
      pos.hash(hasher);
      states.hash(hasher);
      frame[pos].inner().hash(hasher);
    }
    query.missing().hash(hasher);
  }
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
  costs: &ProfiledCosts,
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
      costs,
      &phase,
      &mut BuildStats::default(),
    )?;
    starts.push(local);
  }
  let mut best: Option<(Mat, (i64, usize))> = None;
  for mut local in starts {
    loop {
      let before = (costs.tree_score(&local), local.parsimony());
      spr_round(&mut local, local_queries, costs, &phase)?;
      let after = (costs.tree_score(&local), local.parsimony());
      if after >= before {
        break;
      }
    }
    let key = (costs.tree_score(&local), local.parsimony());
    if best.as_ref().is_none_or(|(_, best_key)| key < *best_key) {
      best = Some((local, key));
    }
  }
  best
    .map(|(local, _)| local)
    .ok_or_else(|| make_internal_report!("Local rebuild produced no tree"))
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

  fn score(&self, mat: &Mat, costs: &ProfiledCosts) -> (i64, usize) {
    let mut score = 0_i64;
    let mut parsimony = 0_usize;
    for &node in &self.members {
      if let Some((_, edge)) = mat.parent(node) {
        let subs = mat.edge_subs(edge);
        score = score.saturating_add(costs.edge_cost(subs));
        parsimony += subs.len();
      }
    }
    (score, parsimony)
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RebuildParams {
  pub(crate) radius: usize,
  pub(crate) max_leaves: usize,
  pub(crate) orders: usize,
  pub(crate) seed: u64,
}

#[cfg(test)]
mod tests {
  use super::local_problem_signature;
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::mat::Mat;
  use crate::build::query::Query;
  use crate::seq::mutation::Sub;
  use eyre::Report;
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
  fn test_rebuild_signature_isolates_cost_generations_and_outside_boundary_edges() -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let frame = Seq::try_from_str("ACGTACGT")?;
    let q = Query::from_seq(&Seq::try_from_str("ATGTACGT")?, &frame, &alphabet);

    let make_mat = |outside_extra: bool| -> Result<(Mat, treetime_graph::node::GraphNodeKey), Report> {
      let mut graph = Graph::new();
      let root = graph.add_node();
      let boundary = graph.add_node();
      let c1 = graph.add_node();
      let c2 = graph.add_node();
      let e0 = graph.add_edge(root, boundary)?;
      let e1 = graph.add_edge(boundary, c1)?;
      let e2 = graph.add_edge(boundary, c2)?;
      let max_e = e0.as_usize().max(e1.as_usize()).max(e2.as_usize()) + 1;
      let mut subs = vec![vec![]; max_e];
      subs[e1.as_usize()] = vec![sub(b'C', 1, b'T')];
      subs[e2.as_usize()] = if outside_extra {
        vec![sub(b'G', 2, b'A'), sub(b'T', 3, b'C')]
      } else {
        vec![sub(b'G', 2, b'A')]
      };
      let samples = BTreeMap::from([(c1, 0), (c2, 1)]);
      Ok((Mat::from_parts(graph, root, frame.clone(), subs, samples), boundary))
    };

    let (mat_a, b_a) = make_mat(false)?;
    let (mat_b, b_b) = make_mat(true)?;

    let sig_gen1 = local_problem_signature(&mat_a, &[b_a], 100, 1, 1, std::slice::from_ref(&q), &frame);
    let sig_gen2 = local_problem_signature(&mat_a, &[b_a], 100, 1, 2, std::slice::from_ref(&q), &frame);
    assert_ne!(sig_gen1, sig_gen2, "cache signatures must differ across cost generations");

    let sig_outside_changed = local_problem_signature(&mat_b, &[b_b], 100, 1, 1, std::slice::from_ref(&q), &frame);
    assert_ne!(
      sig_gen1, sig_outside_changed,
      "cache signatures must invalidate when an outside child edge of a boundary leaf changes"
    );
    Ok(())
  }
}
