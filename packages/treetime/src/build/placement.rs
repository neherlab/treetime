use crate::build::mat::Mat;
use crate::build::query::Query;
use crate::make_internal_report;
use crate::seq::mutation::Sub;
use eyre::Report;
use std::cmp::Reverse;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::Seq;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Target {
  Node(GraphNodeKey),
  Edge(GraphEdgeKey),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Placement {
  pub(crate) target: Target,
  pub(crate) cost: usize,
  pub(crate) n_best: usize,
  pub(crate) visited: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct EdgeScore {
  delta: isize,
  shared: usize,
}

pub(crate) fn score_edge(subs: &[Sub], query: &Query, reference: &Seq) -> EdgeScore {
  let mut score = EdgeScore { delta: 0, shared: 0 };
  for sub in subs {
    let Some(states) = query.states(sub.pos(), reference) else {
      continue;
    };
    match (states.contains(sub.qry()), states.contains(sub.reff())) {
      (true, false) => {
        score.delta -= 1;
        score.shared += 1;
      },
      (false, true) => score.delta += 1,
      _ => {},
    }
  }
  score
}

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

fn signed(value: usize) -> isize {
  isize::try_from(value).unwrap_or(isize::MAX)
}

pub(crate) fn place_exhaustive(mat: &Mat, query: &Query, prefer: Option<Target>) -> Result<Placement, Report> {
  let reference = mat.reference();
  let mut best = Best::new(prefer);
  let bound = |node: GraphNodeKey, cost: isize| cost - signed(mat.depth_below(node));
  let mut stack = vec![(mat.root(), signed(query.root_cost(reference)))];
  let mut children = vec![];
  let mut visited = 0;
  while let Some((node, cost)) = stack.pop() {
    if bound(node, cost) > best.cost {
      continue;
    }
    visited += 1;
    offer_node(mat, &mut best, node, cost);
    children.clear();
    for (child, edge) in mat.children(node) {
      let score = score_edge(mat.edge_subs(edge), query, reference);
      offer_edge(mat, &mut best, edge, cost, score);
      let child_cost = cost + score.delta;
      if bound(child, child_cost) <= best.cost {
        children.push((bound(child, child_cost), child, child_cost));
      }
    }
    children.sort_unstable_by_key(|&(bound, child, _)| (Reverse(bound), child));
    stack.extend(children.iter().map(|&(_, child, child_cost)| (child, child_cost)));
  }
  best.finish(visited)
}
