use crate::build::costs::ProfiledCosts;
use crate::build::mat::{Mat, SiteSketch};
use crate::build::query::Query;
use crate::make_internal_report;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::SmallVec;
use std::cmp::Reverse;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::Seq;

pub(crate) fn shared_positions(subs: &[Sub], query: &Query, reference: &Seq) -> Vec<usize> {
  subs
    .iter()
    .filter(|sub| {
      query
        .states(sub.pos(), reference)
        .is_some_and(|states| states.contains(sub.qry()) && !states.contains(sub.reff()))
    })
    .map(Sub::pos)
    .collect()
}

/// Maximum `root_cost` for which the 512-bit `SiteSketch` lower bound stays sparse enough to prune
/// productively; above this threshold the sketch saturates and the lightweight depth-only loop is
/// strictly faster while producing the exact same placement.
const SKETCH_MAX_ROOT_COST: usize = 256;

/// Composite objective `(score, count)` ordered lexicographically: lower profiled score first,
/// breaking exact score ties by fewer mutations.
type ScoreKey = (i64, usize);

const MAX_SCORE_KEY: ScoreKey = (i64::MAX, usize::MAX);

pub(crate) fn place_exhaustive(
  mat: &Mat,
  query: &Query,
  prefer: Option<Target>,
  costs: &ProfiledCosts,
) -> Result<Placement, Report> {
  let reference = mat.reference();
  let mut root_cost = 0_usize;
  let mut root_pen = 0_i64;
  let mut root_normal = 0_usize;
  let track_normal = costs.normal_excess() > 0;
  for &(pos, states) in query.entries() {
    let r = reference[pos];
    if !states.contains(r) {
      root_cost += 1;
      if !costs.is_uniform() {
        root_pen = root_pen.saturating_add(costs.min_allowed_penalty(pos, r, states));
        if track_normal && !costs.is_hyper_site(pos) {
          root_normal += 1;
        }
      }
    }
  }
  let root_state = NodeCost {
    count: signed(root_cost),
    pen: root_pen,
    normal: signed(root_normal),
  };
  let prefer_bound = target_cost_upper_bound(mat, query, reference, root_state, prefer, costs);
  if root_cost > SKETCH_MAX_ROOT_COST || mat.depth_below(mat.root()) == 0 {
    return place_depth_only(mat, query, reference, root_state, prefer, prefer_bound, costs);
  }
  place_with_sketch(mat, query, reference, root_state, prefer, prefer_bound, costs)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct NodeCost {
  count: isize,
  pen: i64,
  normal: isize,
}

impl NodeCost {
  #[inline]
  fn step(self, score: EdgeScore) -> Self {
    Self {
      count: self.count + score.delta,
      pen: self.pen.saturating_add(score.pen_delta),
      normal: self.normal + score.normal_delta,
    }
  }

  #[inline]
  fn unsigned_count(self) -> usize {
    usize::try_from(self.count).unwrap_or(0)
  }

  #[inline]
  fn unsigned_normal(self) -> usize {
    usize::try_from(self.normal).unwrap_or(0)
  }
}

fn cost_at_node(
  mat: &Mat,
  query: &Query,
  reference: &Seq,
  root_state: NodeCost,
  node: GraphNodeKey,
  costs: &ProfiledCosts,
) -> NodeCost {
  let mut path: SmallVec<[GraphEdgeKey; 32]> = SmallVec::new();
  let mut current = node;
  while let Some((parent, edge)) = mat.parent(current) {
    path.push(edge);
    current = parent;
  }
  let mut state = root_state;
  for &edge in path.iter().rev() {
    let score = score_edge(mat.edge_subs(edge), query, reference, costs);
    state = state.step(score);
  }
  state
}

fn target_cost_upper_bound(
  mat: &Mat,
  query: &Query,
  reference: &Seq,
  root_state: NodeCost,
  prefer: Option<Target>,
  costs: &ProfiledCosts,
) -> ScoreKey {
  let Some(target) = prefer else {
    return MAX_SCORE_KEY;
  };
  match target {
    Target::Node(node) => {
      if !mat.has_node(node) || mat.is_leaf(node) {
        return MAX_SCORE_KEY;
      }
      let state = cost_at_node(mat, query, reference, root_state, node, costs);
      node_score_key(state, costs)
    },
    Target::Edge(edge) => {
      if !mat.has_edge(edge) {
        return MAX_SCORE_KEY;
      }
      let (parent, child) = mat.edge_endpoints(edge);
      let subs = mat.edge_subs(edge);
      let score = score_edge(subs, query, reference, costs);
      let parent_state = cost_at_node(mat, query, reference, root_state, parent, costs);
      if score.shared > 0 && (score.shared < subs.len() || mat.is_leaf(child)) {
        edge_split_score_key(parent_state, subs.len(), score, costs)
      } else if !mat.is_leaf(parent) {
        node_score_key(parent_state, costs)
      } else {
        MAX_SCORE_KEY
      }
    },
  }
}

#[inline]
fn node_score_key(state: NodeCost, costs: &ProfiledCosts) -> ScoreKey {
  let count = state.unsigned_count();
  (costs.edge_cost_from_parts(count, state.pen), count)
}

#[inline]
fn edge_split_score_key(
  parent_state: NodeCost,
  edge_len: usize,
  score: EdgeScore,
  costs: &ProfiledCosts,
) -> ScoreKey {
  let attach_count = parent_state.unsigned_count().saturating_sub(score.shared);
  let attach_pen = parent_state.pen.saturating_sub(score.shared_pen);
  let attach_score = costs.edge_cost_from_parts(attach_count, attach_pen);
  let split = costs.split_cost(edge_len, score.shared);
  (attach_score.saturating_add(split), attach_count)
}

#[inline]
fn subtree_lower_bound(state: NodeCost, max_gain: usize, costs: &ProfiledCosts) -> ScoreKey {
  let count = state.unsigned_count();
  let m_min = count.saturating_sub(max_gain);
  if costs.is_uniform() {
    return (i64::try_from(m_min).unwrap_or(i64::MAX), m_min);
  }
  let base = costs.branch_cost(m_min);
  let excess = costs.normal_excess();
  let lb = if excess > 0 {
    let min_normal = state.unsigned_normal().saturating_sub(max_gain);
    let normal_lb = i64::try_from(min_normal).unwrap_or(i64::MAX).saturating_mul(excess);
    base.saturating_add(normal_lb)
  } else {
    base
  };
  (lb, m_min)
}

fn place_depth_only(
  mat: &Mat,
  query: &Query,
  reference: &Seq,
  root_state: NodeCost,
  prefer: Option<Target>,
  prefer_bound: ScoreKey,
  costs: &ProfiledCosts,
) -> Result<Placement, Report> {
  let mut best = Best::new(prefer);
  let mut stack = vec![(mat.root(), root_state)];
  let mut children: Vec<(ScoreKey, GraphNodeKey, NodeCost)> = vec![];
  let mut visited = 0;
  while let Some((node, state)) = stack.pop() {
    let limit = best.key.min(prefer_bound);
    let bound = subtree_lower_bound(state, mat.depth_below(node), costs);
    if bound > limit {
      continue;
    }
    visited += 1;
    offer_node(mat, &mut best, node, state, costs);
    children.clear();
    for (child, edge) in mat.children(node) {
      let subs = mat.edge_subs(edge);
      let score = score_edge(subs, query, reference, costs);
      offer_edge(mat, &mut best, edge, state, score, costs);
      if mat.is_leaf(child) {
        continue;
      }
      let limit = best.key.min(prefer_bound);
      let child_state = state.step(score);
      let child_bound = subtree_lower_bound(child_state, mat.depth_below(child), costs);
      if child_bound <= limit {
        children.push((child_bound, child, child_state));
      }
    }
    children.sort_unstable_by_key(|&(bound, child, _)| (Reverse(bound), child));
    stack.extend(children.iter().map(|&(_, child, child_state)| (child, child_state)));
  }
  best.finish(visited)
}

fn place_with_sketch(
  mat: &Mat,
  query: &Query,
  reference: &Seq,
  root_state: NodeCost,
  prefer: Option<Target>,
  prefer_bound: ScoreKey,
  costs: &ProfiledCosts,
) -> Result<Placement, Report> {
  let mut best = Best::new(prefer);
  let mut root_sketch = SiteSketch::default();
  let mut root_slack = 0_usize;
  for &(pos, states) in query.entries() {
    if !states.contains(reference[pos]) && !root_sketch.insert(pos) {
      root_slack += 1;
    }
  }
  let lower_bound = |node: GraphNodeKey, state: NodeCost, sketch: &SiteSketch, slack: usize, limit: ScoreKey| -> ScoreKey {
    let depth = mat.depth_below(node);
    let depth_bound = subtree_lower_bound(state, depth, costs);
    if depth == 0 || depth_bound > limit {
      return depth_bound;
    }
    let node_sketch = mat.sketch_below(node);
    let max_gain = depth.min(sketch.intersection_count(&node_sketch).saturating_add(slack));
    subtree_lower_bound(state, max_gain, costs)
  };
  let mut stack = vec![(mat.root(), root_state, root_sketch, root_slack)];
  let mut children: Vec<(ScoreKey, GraphNodeKey, NodeCost, usize)> = vec![];
  let mut child_sketches: Vec<(SiteSketch, usize)> = vec![];
  let mut visited = 0;
  while let Some((node, state, mismatch_sketch, mismatch_slack)) = stack.pop() {
    let limit = best.key.min(prefer_bound);
    if lower_bound(node, state, &mismatch_sketch, mismatch_slack, limit) > limit {
      continue;
    }
    visited += 1;
    offer_node(mat, &mut best, node, state, costs);
    children.clear();
    child_sketches.clear();
    for (child, edge) in mat.children(node) {
      let subs = mat.edge_subs(edge);
      let score = score_edge(subs, query, reference, costs);
      offer_edge(mat, &mut best, edge, state, score, costs);
      if mat.is_leaf(child) {
        continue;
      }
      let limit = best.key.min(prefer_bound);
      let child_state = state.step(score);
      let depth = mat.depth_below(child);
      let depth_bound = subtree_lower_bound(child_state, depth, costs);
      if depth_bound > limit {
        continue;
      }
      let mut child_sketch = mismatch_sketch;
      let mut child_slack = mismatch_slack;
      if score.diverged > 0 {
        add_diverging_to_sketch(subs, query, reference, &mut child_sketch, &mut child_slack);
      }
      let max_gain = depth.min(
        child_sketch
          .intersection_count(&mat.sketch_below(child))
          .saturating_add(child_slack),
      );
      let child_bound = subtree_lower_bound(child_state, max_gain, costs);
      if child_bound <= limit {
        let sketch_idx = child_sketches.len();
        child_sketches.push((child_sketch, child_slack));
        children.push((child_bound, child, child_state, sketch_idx));
      }
    }
    children.sort_unstable_by_key(|&(bound, child, _, _)| (Reverse(bound), child));
    stack.extend(children.iter().map(|&(_, child, child_state, sketch_idx)| {
      let (child_sketch, child_slack) = child_sketches[sketch_idx];
      (child, child_state, child_sketch, child_slack)
    }));
  }
  best.finish(visited)
}

fn add_diverging_to_sketch(
  subs: &[Sub],
  query: &Query,
  reference: &Seq,
  mismatch_sketch: &mut SiteSketch,
  mismatch_slack: &mut usize,
) {
  for sub in subs {
    let Some(states) = query.states(sub.pos(), reference) else {
      continue;
    };
    if !states.contains(sub.qry()) && states.contains(sub.reff()) && !mismatch_sketch.insert(sub.pos()) {
      *mismatch_slack += 1;
    }
  }
}

fn score_edge(subs: &[Sub], query: &Query, reference: &Seq, costs: &ProfiledCosts) -> EdgeScore {
  let uniform = costs.is_uniform();
  let track_normal = costs.normal_excess() > 0;
  let mut score = EdgeScore {
    delta: 0,
    shared: 0,
    diverged: 0,
    pen_delta: 0,
    shared_pen: 0,
    normal_delta: 0,
  };
  for sub in subs {
    let pos = sub.pos();
    let Some(states) = query.states(pos, reference) else {
      continue;
    };
    let has_qry = states.contains(sub.qry());
    let has_ref = states.contains(sub.reff());
    match (has_qry, has_ref) {
      (true, false) => {
        score.delta -= 1;
        score.shared += 1;
        if !uniform {
          let old_pen = costs.min_allowed_penalty(pos, sub.reff(), states);
          score.pen_delta = score.pen_delta.saturating_sub(old_pen);
          score.shared_pen = score.shared_pen.saturating_add(old_pen);
          if track_normal && !costs.is_hyper_site(pos) {
            score.normal_delta -= 1;
          }
        }
      },
      (false, true) => {
        score.delta += 1;
        score.diverged += 1;
        if !uniform {
          let new_pen = costs.min_allowed_penalty(pos, sub.qry(), states);
          score.pen_delta = score.pen_delta.saturating_add(new_pen);
          if track_normal && !costs.is_hyper_site(pos) {
            score.normal_delta += 1;
          }
        }
      },
      (false, false) => {
        if !uniform {
          let old_pen = costs.min_allowed_penalty(pos, sub.reff(), states);
          let new_pen = costs.min_allowed_penalty(pos, sub.qry(), states);
          score.pen_delta = score.pen_delta.saturating_add(new_pen.saturating_sub(old_pen));
        }
      },
      (true, true) => {},
    }
  }
  score
}

fn offer_node(mat: &Mat, best: &mut Best, node: GraphNodeKey, state: NodeCost, costs: &ProfiledCosts) {
  if !mat.is_leaf(node) {
    best.offer(Target::Node(node), node_score_key(state, costs));
  }
}

fn offer_edge(
  mat: &Mat,
  best: &mut Best,
  edge: GraphEdgeKey,
  parent_state: NodeCost,
  score: EdgeScore,
  costs: &ProfiledCosts,
) {
  let edge_len = mat.edge_subs(edge).len();
  if score.shared > 0 && score.shared < edge_len {
    best.offer(
      Target::Edge(edge),
      edge_split_score_key(parent_state, edge_len, score, costs),
    );
  } else if score.shared > 0 {
    let (_, child) = mat.edge_endpoints(edge);
    if mat.is_leaf(child) {
      best.offer(
        Target::Edge(edge),
        edge_split_score_key(parent_state, edge_len, score, costs),
      );
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct EdgeScore {
  delta: isize,
  shared: usize,
  diverged: usize,
  pen_delta: i64,
  shared_pen: i64,
  normal_delta: isize,
}

struct Best {
  target: Option<Target>,
  key: ScoreKey,
  n_best: usize,
  prefer: Option<Target>,
}

impl Best {
  fn new(prefer: Option<Target>) -> Self {
    Self {
      target: None,
      key: MAX_SCORE_KEY,
      n_best: 0,
      prefer,
    }
  }

  fn offer(&mut self, target: Target, key: ScoreKey) {
    let rank = |t: Target| (Some(t) != self.prefer, matches!(t, Target::Edge(_)), t);
    if key < self.key {
      self.key = key;
      self.target = Some(target);
      self.n_best = 1;
    } else if key == self.key {
      self.n_best += 1;
      if self.target.is_none_or(|current| rank(target) < rank(current)) {
        self.target = Some(target);
      }
    }
  }

  fn finish(self, visited: usize) -> Result<Placement, Report> {
    let target = self
      .target
      .ok_or_else(|| make_internal_report!("Placement search evaluated no candidate"))?;
    Ok(Placement {
      target,
      score: self.key.0,
      cost: self.key.1,
      n_best: self.n_best,
      visited,
    })
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Placement {
  pub(crate) target: Target,
  pub(crate) score: i64,
  pub(crate) cost: usize,
  pub(crate) n_best: usize,
  pub(crate) visited: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Target {
  Node(GraphNodeKey),
  Edge(GraphEdgeKey),
}

fn signed(value: usize) -> isize {
  isize::try_from(value).unwrap_or(isize::MAX)
}

#[cfg(test)]
mod tests {
  use super::{Best, NodeCost, Placement, Target, offer_edge, offer_node, place_exhaustive, score_edge, signed};
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::costs::{ProfiledCosts, RateModel};
  use crate::build::counts::{ColumnAssignment, collect_mat_mutation_stats};
  use crate::build::insert::{Insertee, insert};
  use crate::build::mat::Mat;
  use crate::build::query::Query;
  use crate::partition::resolve::{PartitionLayout, PartitionOrigin};
  use crate::progress::NoopProgress;
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use rand::RngExt;
  use treetime_primitives::{AsciiChar, Seq};
  use treetime_utils::sync::random::get_random_number_generator;

  /// Full unpruned DFS over every node and edge in `mat`, used as an exact oracle for `place_exhaustive`.
  fn place_unpruned(
    mat: &Mat,
    query: &Query,
    prefer: Option<Target>,
    costs: &ProfiledCosts,
  ) -> Result<Placement, Report> {
    let reference = mat.reference();
    let mut root_cost = query.root_cost(reference);
    let mut root_pen = 0_i64;
    if !costs.is_uniform() {
      root_cost = 0;
      for &(pos, states) in query.entries() {
        let r = reference[pos];
        if !states.contains(r) {
          root_cost += 1;
          root_pen = root_pen.saturating_add(costs.min_allowed_penalty(pos, r, states));
        }
      }
    }
    let root_state = NodeCost {
      count: signed(root_cost),
      pen: root_pen,
      normal: 0,
    };
    let mut best = Best::new(prefer);
    let mut stack = vec![(mat.root(), root_state)];
    let mut visited = 0;
    while let Some((node, state)) = stack.pop() {
      visited += 1;
      offer_node(mat, &mut best, node, state, costs);
      for (child, edge) in mat.children(node) {
        let score = score_edge(mat.edge_subs(edge), query, reference, costs);
        offer_edge(mat, &mut best, edge, state, score, costs);
        stack.push((child, state.step(score)));
      }
    }
    best.finish(visited)
  }

  fn build_random_queries(seed: u64, length: usize, n_queries: usize, with_ambiguity: bool) -> (Seq, Vec<Query>) {
    let alphabet = Alphabet::default();
    let bases = *b"ACGTNRYK";
    let mut rng = get_random_number_generator(seed);
    let reference: Seq = std::iter::repeat_with(|| AsciiChar::try_new(bases[rng.random_range(0..4)]).unwrap())
      .take(length)
      .collect();
    let mut clades = vec![reference.clone()];
    for _ in 0..8 {
      let mut seq = reference.clone();
      for _ in 0..10 {
        let pos = rng.random_range(0..length);
        seq[pos] = AsciiChar::try_new(bases[rng.random_range(0..4)]).unwrap();
      }
      clades.push(seq);
    }
    let mut queries = Vec::new();
    for i in 0..n_queries {
      let mut seq = clades[i % clades.len()].clone();
      for _ in 0..4 {
        let pos = rng.random_range(0..length);
        let ch = if with_ambiguity && rng.random_range(0..8) == 0 {
          bases[rng.random_range(4..bases.len())]
        } else {
          bases[rng.random_range(0..4)]
        };
        seq[pos] = AsciiChar::try_new(ch).unwrap();
      }
      queries.push(Query::from_seq(&seq, &reference, &alphabet));
    }
    (reference, queries)
  }

  #[test]
  fn test_place_exhaustive_matches_unpruned_scan_through_inserts_and_detaches() -> Result<(), Report> {
    let (reference, queries) = build_random_queries(42, 120, 48, true);
    let uniform = ProfiledCosts::uniform();

    let mut mat = Mat::new(reference);
    let mut total_bounded_visits = 0_usize;
    let mut total_unpruned_visits = 0_usize;
    for (sample, query) in queries.iter().enumerate() {
      let bounded = place_exhaustive(&mat, query, None, &uniform)?;
      let unpruned = place_unpruned(&mat, query, None, &uniform)?;
      assert_eq!(bounded.target, unpruned.target, "sample {sample}");
      assert_eq!(bounded.score, unpruned.score, "sample {sample}");
      assert_eq!(bounded.cost, unpruned.cost, "sample {sample}");
      assert_eq!(bounded.n_best, unpruned.n_best, "sample {sample}");
      total_bounded_visits += bounded.visited;
      total_unpruned_visits += unpruned.visited;
      insert(&mut mat, query, bounded.target, Insertee::Sample(sample), &uniform)?;
    }
    assert!(
      total_bounded_visits < total_unpruned_visits,
      "expected site-sketch bound to prune visits ({total_bounded_visits} vs {total_unpruned_visits})"
    );

    // Also verify after detachments and re-insertions (SPR moves) with `prefer` set.
    let nodes = mat.preorder();
    for &node in nodes.iter().rev().take(20) {
      if !mat.has_node(node) || mat.parent(node).is_none() {
        continue;
      }
      let Some(sample) = mat.sample_of(node) else {
        continue;
      };
      let undo = mat.detach_with_undo(node, &uniform)?;
      let prefer = match undo.reattach_hint {
        [Some(_), Some(child)] => mat.parent(child).map(|(_, merged)| Target::Edge(merged)),
        [Some(parent), None] => Some(Target::Node(parent)),
        _ => None,
      };
      let bounded = place_exhaustive(&mat, &queries[sample], prefer, &uniform)?;
      let unpruned = place_unpruned(&mat, &queries[sample], prefer, &uniform)?;
      assert_eq!(bounded.target, unpruned.target, "detached sample {sample}");
      assert_eq!(bounded.score, unpruned.score, "detached sample {sample}");
      assert_eq!(bounded.cost, unpruned.cost, "detached sample {sample}");
      assert_eq!(bounded.n_best, unpruned.n_best, "detached sample {sample}");
      mat.commit_detach(undo)?;
      insert(&mut mat, &queries[sample], bounded.target, Insertee::Subtree(node), &uniform)?;
    }
    Ok(())
  }

  #[test]
  fn test_place_exhaustive_profiled_with_hypervariable_matches_unpruned_and_whole_tree_delta() -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let (reference, queries) = build_random_queries(99, 120, 48, true);
    let uniform = ProfiledCosts::uniform();
    let mut mat = Mat::new(reference);
    for (sample, query) in queries.iter().enumerate() {
      let placement = place_exhaustive(&mat, query, None, &uniform)?;
      insert(&mut mat, query, placement.target, Insertee::Sample(sample), &uniform)?;
    }

    // Build a 3-partition layout with partition 2 acting as a hypervariable partition (two-tier pruning).
    let layouts = vec![
      PartitionLayout {
        number: 1,
        name: Some("p0".to_owned()),
        alignment: 1,
        columns: (0..120).filter(|c| c % 3 == 0 && *c >= 12).collect(),
        origin: PartitionOrigin::default(),
      },
      PartitionLayout {
        number: 2,
        name: Some("p1".to_owned()),
        alignment: 1,
        columns: (0..120).filter(|c| c % 3 != 0 && *c >= 12).collect(),
        origin: PartitionOrigin::default(),
      },
      PartitionLayout {
        number: 3,
        name: Some("hypervariable".to_owned()),
        alignment: 1,
        columns: (0..12).collect(),
        origin: PartitionOrigin::default(),
      },
    ];
    let assign = ColumnAssignment::from_layouts(120, &layouts)?;
    let stats = collect_mat_mutation_stats(&mat, &alphabet, &assign, None)?;
    let costs = ProfiledCosts::compile(&stats, &alphabet, &assign, Some(2), RateModel::Directed, 1, &NoopProgress)?;

    // Verify exact agreement between pruned search, unpruned oracle, and whole-tree score delta!
    let mut total_bounded_visits = 0_usize;
    let mut total_unpruned_visits = 0_usize;
    let nodes = mat.preorder();
    for &node in nodes.iter().rev().take(25) {
      if !mat.has_node(node) || mat.parent(node).is_none() {
        continue;
      }
      let Some(sample) = mat.sample_of(node) else {
        continue;
      };
      let score_before = costs.tree_score(&mat);
      let undo = mat.detach_with_undo(node, &costs)?;
      let score_detached = costs.tree_score(&mat);
      assert_eq!(score_detached - score_before, undo.delta_score, "detach delta mismatch");

      let prefer = match undo.reattach_hint {
        [Some(_), Some(child)] => mat.parent(child).map(|(_, merged)| Target::Edge(merged)),
        [Some(parent), None] => Some(Target::Node(parent)),
        _ => None,
      };
      let bounded = place_exhaustive(&mat, &queries[sample], prefer, &costs)?;
      let unpruned = place_unpruned(&mat, &queries[sample], prefer, &costs)?;
      assert_eq!(bounded.target, unpruned.target, "profiled target sample {sample}");
      assert_eq!(bounded.score, unpruned.score, "profiled score sample {sample}");
      assert_eq!(bounded.cost, unpruned.cost, "profiled cost sample {sample}");
      assert_eq!(bounded.n_best, unpruned.n_best, "profiled n_best sample {sample}");
      total_bounded_visits += bounded.visited;
      total_unpruned_visits += unpruned.visited;

      mat.commit_detach(undo)?;
      let inserted = insert(&mut mat, &queries[sample], bounded.target, Insertee::Subtree(node), &costs)?;
      let score_after = costs.tree_score(&mat);
      assert_eq!(inserted.cost, bounded.cost);
      assert_eq!(inserted.score, bounded.score);
      assert_eq!(score_after - score_detached, inserted.score, "insert delta mismatch");
    }
    assert!(
      total_bounded_visits < total_unpruned_visits,
      "expected profiled two-tier sketch bound to prune ({total_bounded_visits} vs {total_unpruned_visits})"
    );
    Ok(())
  }

  #[test]
  fn test_place_exhaustive_high_divergence_depth_only_matches_unpruned() -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let bases = *b"ACGT";
    let mut rng = get_random_number_generator(7);
    let length = 600;
    let reference: Seq = std::iter::repeat_with(|| AsciiChar::try_new(bases[rng.random_range(0..4)]).unwrap())
      .take(length)
      .collect();
    let mut queries = Vec::new();
    for _ in 0..16 {
      let mut seq = reference.clone();
      for pos in 0..length {
        if rng.random_range(0..10) < 6 {
          seq[pos] = AsciiChar::try_new(bases[rng.random_range(0..4)]).unwrap();
        }
      }
      queries.push(Query::from_seq(&seq, &reference, &alphabet));
    }
    let uniform = ProfiledCosts::uniform();
    let mut mat = Mat::new(reference);
    for (sample, query) in queries.iter().enumerate() {
      let bounded = place_exhaustive(&mat, query, None, &uniform)?;
      let unpruned = place_unpruned(&mat, query, None, &uniform)?;
      assert_eq!(bounded.target, unpruned.target, "high-div sample {sample}");
      assert_eq!(bounded.score, unpruned.score, "high-div sample {sample}");
      assert_eq!(bounded.cost, unpruned.cost, "high-div sample {sample}");
      assert_eq!(bounded.n_best, unpruned.n_best, "high-div sample {sample}");
      insert(&mut mat, query, bounded.target, Insertee::Sample(sample), &uniform)?;
    }
    // Also check profiled costs on the depth-only path (`root_cost > SKETCH_MAX_ROOT_COST`).
    let assign = ColumnAssignment::whole(length);
    let stats = collect_mat_mutation_stats(&mat, &alphabet, &assign, None)?;
    let costs = ProfiledCosts::compile(&stats, &alphabet, &assign, None, RateModel::Directed, 1, &NoopProgress)?;
    for query in queries.iter().take(4) {
      let bounded = place_exhaustive(&mat, query, None, &costs)?;
      let unpruned = place_unpruned(&mat, query, None, &costs)?;
      assert_eq!(bounded.target, unpruned.target);
      assert_eq!(bounded.score, unpruned.score);
      assert_eq!(bounded.cost, unpruned.cost);
      assert_eq!(bounded.n_best, unpruned.n_best);
    }
    Ok(())
  }
}
