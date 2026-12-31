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

pub(crate) fn place_exhaustive(mat: &Mat, query: &Query, prefer: Option<Target>) -> Result<Placement, Report> {
  let reference = mat.reference();
  let mut root_cost = 0_usize;
  for &(pos, states) in query.entries() {
    if !states.contains(reference[pos]) {
      root_cost += 1;
    }
  }
  // Pre-evaluate `prefer` (when supplied by SPR) to obtain an exact upper bound on the optimal
  // placement cost before starting the DFS from the root. Pruning against `best.cost.min(prefer_bound)`
  // preserves exact `target`, `cost`, and `n_best` while letting the search prune irrelevant clades
  // immediately at the root.
  let prefer_bound = target_cost_upper_bound(mat, query, reference, root_cost, prefer);
  if root_cost > SKETCH_MAX_ROOT_COST || mat.depth_below(mat.root()) == 0 {
    return place_depth_only(mat, query, reference, root_cost, prefer, prefer_bound);
  }
  place_with_sketch(mat, query, reference, root_cost, prefer, prefer_bound)
}

fn cost_at_node(mat: &Mat, query: &Query, reference: &Seq, root_cost: usize, node: GraphNodeKey) -> isize {
  let mut path: SmallVec<[GraphEdgeKey; 32]> = SmallVec::new();
  let mut current = node;
  while let Some((parent, edge)) = mat.parent(current) {
    path.push(edge);
    current = parent;
  }
  let mut cost = signed(root_cost);
  for &edge in path.iter().rev() {
    cost += score_edge(mat.edge_subs(edge), query, reference).delta;
  }
  cost
}

fn target_cost_upper_bound(
  mat: &Mat,
  query: &Query,
  reference: &Seq,
  root_cost: usize,
  prefer: Option<Target>,
) -> isize {
  let Some(target) = prefer else {
    return isize::MAX;
  };
  match target {
    Target::Node(node) => {
      if !mat.has_node(node) || mat.is_leaf(node) {
        return isize::MAX;
      }
      cost_at_node(mat, query, reference, root_cost, node)
    },
    Target::Edge(edge) => {
      if !mat.has_edge(edge) {
        return isize::MAX;
      }
      let (parent, child) = mat.edge_endpoints(edge);
      let subs = mat.edge_subs(edge);
      let score = score_edge(subs, query, reference);
      let parent_cost = cost_at_node(mat, query, reference, root_cost, parent);
      if score.shared > 0 && (score.shared < subs.len() || mat.is_leaf(child)) {
        parent_cost - signed(score.shared)
      } else if !mat.is_leaf(parent) {
        parent_cost
      } else {
        isize::MAX
      }
    },
  }
}

fn place_depth_only(
  mat: &Mat,
  query: &Query,
  reference: &Seq,
  root_cost: usize,
  prefer: Option<Target>,
  prefer_bound: isize,
) -> Result<Placement, Report> {
  let mut best = Best::new(prefer);
  let mut stack = vec![(mat.root(), signed(root_cost))];
  let mut children: Vec<(isize, GraphNodeKey, isize)> = vec![];
  let mut visited = 0;
  while let Some((node, cost)) = stack.pop() {
    let limit = best.cost.min(prefer_bound);
    if cost - signed(mat.depth_below(node)) > limit {
      continue;
    }
    visited += 1;
    offer_node(mat, &mut best, node, cost);
    children.clear();
    for (child, edge) in mat.children(node) {
      let score = score_edge(mat.edge_subs(edge), query, reference);
      offer_edge(mat, &mut best, edge, cost, score);
      if mat.is_leaf(child) {
        continue;
      }
      let limit = best.cost.min(prefer_bound);
      let child_cost = cost + score.delta;
      let child_bound = child_cost - signed(mat.depth_below(child));
      if child_bound <= limit {
        children.push((child_bound, child, child_cost));
      }
    }
    children.sort_unstable_by_key(|&(bound, child, _)| (Reverse(bound), child));
    stack.extend(children.iter().map(|&(_, child, child_cost)| (child, child_cost)));
  }
  best.finish(visited)
}

fn place_with_sketch(
  mat: &Mat,
  query: &Query,
  reference: &Seq,
  root_cost: usize,
  prefer: Option<Target>,
  prefer_bound: isize,
) -> Result<Placement, Report> {
  let mut best = Best::new(prefer);
  let mut root_sketch = SiteSketch::default();
  let mut root_slack = 0_usize;
  for &(pos, states) in query.entries() {
    if !states.contains(reference[pos]) && !root_sketch.insert(pos) {
      root_slack += 1;
    }
  }
  // Sound O(1) lower bound on the best placement cost anywhere below `node`, combining `depth_below`
  // with the 512-bit `SiteSketch` of substituted sites below `node`.
  //
  // Every site where a descendant `w` can improve on `node` must be mutated below `node` (so its bit
  // is set in `sketch_below(node)`) and must either already disagree at the root or have diverged on
  // a `+1` step along `root -> node` (so it was inserted into `mismatch_sketch`, with every hash
  // collision accounted for in `mismatch_slack`). Thus `hits <= popcnt(mismatch_sketch & sketch) + slack`.
  let lower_bound = |node: GraphNodeKey, cost: isize, sketch: &SiteSketch, slack: usize, limit: isize| -> isize {
    let depth = mat.depth_below(node);
    let depth_bound = cost - signed(depth);
    if depth == 0 || depth_bound > limit {
      return depth_bound;
    }
    let node_sketch = mat.sketch_below(node);
    let max_gain = depth.min(sketch.intersection_count(&node_sketch) + slack);
    cost - signed(max_gain)
  };
  let mut stack = vec![(mat.root(), signed(root_cost), root_sketch, root_slack)];
  let mut children: Vec<(isize, GraphNodeKey, isize, usize)> = vec![];
  let mut child_sketches: Vec<(SiteSketch, usize)> = vec![];
  let mut visited = 0;
  while let Some((node, cost, mismatch_sketch, mismatch_slack)) = stack.pop() {
    let limit = best.cost.min(prefer_bound);
    if lower_bound(node, cost, &mismatch_sketch, mismatch_slack, limit) > limit {
      continue;
    }
    visited += 1;
    offer_node(mat, &mut best, node, cost);
    children.clear();
    child_sketches.clear();
    for (child, edge) in mat.children(node) {
      let subs = mat.edge_subs(edge);
      let score = score_edge(subs, query, reference);
      offer_edge(mat, &mut best, edge, cost, score);
      if mat.is_leaf(child) {
        continue;
      }
      let limit = best.cost.min(prefer_bound);
      let child_cost = cost + score.delta;
      let depth = mat.depth_below(child);
      let depth_bound = child_cost - signed(depth);
      if depth_bound > limit {
        continue;
      }
      let mut child_sketch = mismatch_sketch;
      let mut child_slack = mismatch_slack;
      if score.diverged > 0 {
        add_diverging_to_sketch(subs, query, reference, &mut child_sketch, &mut child_slack);
      }
      let max_gain = depth.min(child_sketch.intersection_count(&mat.sketch_below(child)) + child_slack);
      let child_bound = child_cost - signed(max_gain);
      if child_bound <= limit {
        let sketch_idx = child_sketches.len();
        child_sketches.push((child_sketch, child_slack));
        children.push((child_bound, child, child_cost, sketch_idx));
      }
    }
    children.sort_unstable_by_key(|&(bound, child, _, _)| (Reverse(bound), child));
    stack.extend(children.iter().map(|&(_, child, child_cost, sketch_idx)| {
      let (child_sketch, child_slack) = child_sketches[sketch_idx];
      (child, child_cost, child_sketch, child_slack)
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

fn score_edge(subs: &[Sub], query: &Query, reference: &Seq) -> EdgeScore {
  let mut score = EdgeScore {
    delta: 0,
    shared: 0,
    diverged: 0,
  };
  for sub in subs {
    let Some(states) = query.states(sub.pos(), reference) else {
      continue;
    };
    match (states.contains(sub.qry()), states.contains(sub.reff())) {
      (true, false) => {
        score.delta -= 1;
        score.shared += 1;
      },
      (false, true) => {
        score.delta += 1;
        score.diverged += 1;
      },
      _ => {},
    }
  }
  score
}

fn offer_node(mat: &Mat, best: &mut Best, node: GraphNodeKey, cost: isize) {
  if !mat.is_leaf(node) {
    best.offer(Target::Node(node), cost);
  }
}

fn offer_edge(mat: &Mat, best: &mut Best, edge: GraphEdgeKey, parent_cost: isize, score: EdgeScore) {
  if score.shared > 0 && score.shared < mat.edge_subs(edge).len() {
    best.offer(Target::Edge(edge), parent_cost - signed(score.shared));
  } else if score.shared > 0 {
    let (_, child) = mat.edge_endpoints(edge);
    if mat.is_leaf(child) {
      best.offer(Target::Edge(edge), parent_cost - signed(score.shared));
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct EdgeScore {
  delta: isize,
  shared: usize,
  diverged: usize,
}

struct Best {
  target: Option<Target>,
  cost: isize,
  n_best: usize,
  prefer: Option<Target>,
}

impl Best {
  fn new(prefer: Option<Target>) -> Self {
    Self {
      target: None,
      cost: isize::MAX,
      n_best: 0,
      prefer,
    }
  }

  fn offer(&mut self, target: Target, cost: isize) {
    let rank = |t: Target| (Some(t) != self.prefer, matches!(t, Target::Edge(_)), t);
    if cost < self.cost {
      self.cost = cost;
      self.target = Some(target);
      self.n_best = 1;
    } else if cost == self.cost {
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
      cost: usize::try_from(self.cost)?,
      n_best: self.n_best,
      visited,
    })
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Placement {
  pub(crate) target: Target,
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
  use super::{Best, Placement, Target, offer_edge, offer_node, place_exhaustive, score_edge, signed};
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::insert::{Insertee, insert};
  use crate::build::mat::Mat;
  use crate::build::query::Query;
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use rand::RngExt;
  use treetime_primitives::{AsciiChar, Seq};
  use treetime_utils::sync::random::get_random_number_generator;

  /// Full unpruned DFS over every node and edge in `mat`, used as an exact oracle for `place_exhaustive`.
  fn place_unpruned(mat: &Mat, query: &Query, prefer: Option<Target>) -> Result<Placement, Report> {
    let reference = mat.reference();
    let mut best = Best::new(prefer);
    let mut stack = vec![(mat.root(), signed(query.root_cost(reference)))];
    let mut visited = 0;
    while let Some((node, cost)) = stack.pop() {
      visited += 1;
      offer_node(mat, &mut best, node, cost);
      for (child, edge) in mat.children(node) {
        let score = score_edge(mat.edge_subs(edge), query, reference);
        offer_edge(mat, &mut best, edge, cost, score);
        stack.push((child, cost + score.delta));
      }
    }
    best.finish(visited)
  }

  #[test]
  fn test_place_exhaustive_matches_unpruned_scan_through_inserts_and_detaches() -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let bases = *b"ACGTNRY";
    let mut rng = get_random_number_generator(42);
    let length = 120;
    let reference: Seq = std::iter::repeat_with(|| AsciiChar::try_new(bases[rng.random_range(0..4)]).unwrap())
      .take(length)
      .collect();
    let mut queries = Vec::new();
    let mut clades = vec![reference.clone()];
    for _ in 0..8 {
      let mut seq = reference.clone();
      for _ in 0..10 {
        let pos = rng.random_range(0..length);
        seq[pos] = AsciiChar::try_new(bases[rng.random_range(0..4)]).unwrap();
      }
      clades.push(seq);
    }
    for i in 0..48 {
      let mut seq = clades[i % clades.len()].clone();
      for _ in 0..4 {
        let pos = rng.random_range(0..length);
        let ch = if rng.random_range(0..10) == 0 {
          bases[rng.random_range(4..bases.len())]
        } else {
          bases[rng.random_range(0..4)]
        };
        seq[pos] = AsciiChar::try_new(ch).unwrap();
      }
      queries.push(Query::from_seq(&seq, &reference, &alphabet));
    }

    let mut mat = Mat::new(reference);
    let mut total_bounded_visits = 0_usize;
    let mut total_unpruned_visits = 0_usize;
    for (sample, query) in queries.iter().enumerate() {
      let bounded = place_exhaustive(&mat, query, None)?;
      let unpruned = place_unpruned(&mat, query, None)?;
      assert_eq!(bounded.target, unpruned.target, "sample {sample}");
      assert_eq!(bounded.cost, unpruned.cost, "sample {sample}");
      assert_eq!(bounded.n_best, unpruned.n_best, "sample {sample}");
      total_bounded_visits += bounded.visited;
      total_unpruned_visits += unpruned.visited;
      insert(&mut mat, query, bounded.target, Insertee::Sample(sample))?;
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
      let detached = mat.detach(node)?;
      let prefer = match detached.reattach_hint {
        [Some(_), Some(child)] => mat.parent(child).map(|(_, merged)| Target::Edge(merged)),
        [Some(parent), None] => Some(Target::Node(parent)),
        _ => None,
      };
      let bounded = place_exhaustive(&mat, &queries[sample], prefer)?;
      let unpruned = place_unpruned(&mat, &queries[sample], prefer)?;
      assert_eq!(bounded.target, unpruned.target, "detached sample {sample}");
      assert_eq!(bounded.cost, unpruned.cost, "detached sample {sample}");
      assert_eq!(bounded.n_best, unpruned.n_best, "detached sample {sample}");
      insert(&mut mat, &queries[sample], bounded.target, Insertee::Subtree(node))?;
    }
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
    let mut mat = Mat::new(reference);
    for (sample, query) in queries.iter().enumerate() {
      let bounded = place_exhaustive(&mat, query, None)?;
      let unpruned = place_unpruned(&mat, query, None)?;
      assert_eq!(bounded.target, unpruned.target, "high-div sample {sample}");
      assert_eq!(bounded.cost, unpruned.cost, "high-div sample {sample}");
      assert_eq!(bounded.n_best, unpruned.n_best, "high-div sample {sample}");
      insert(&mut mat, query, bounded.target, Insertee::Sample(sample))?;
    }
    Ok(())
  }
}
