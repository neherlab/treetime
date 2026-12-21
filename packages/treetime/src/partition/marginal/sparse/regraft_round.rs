use crate::cancel::Cancel;
use crate::make_internal_report;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::walk::{Regraft, RegraftWalker, WalkParams, WalkScores, prunable};
use eyre::Report;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use std::collections::BTreeSet;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;

pub(crate) fn propose_moves(
  parts: &[SparseReconstruction],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  params: WalkParams,
  min_gain: f64,
  cancel: &dyn Cancel,
) -> Result<Proposed, Report> {
  if params.max_radius == 0 {
    return Ok(Proposed {
      moves: vec![],
      places: 0,
    });
  }
  let walker = RegraftWalker::new(parts, graph, branch_lengths)?;
  let edges = graph.get_edges().map(|edge| edge.key()).collect::<Vec<_>>();
  let walks = edges
    .into_par_iter()
    .map(|pruned| {
      cancel.check()?;
      best_move(&walker, graph, pruned, params, min_gain, cancel)
    })
    .collect::<Result<Vec<_>, Report>>()?;
  Ok(Proposed {
    places: walks.iter().map(|&(places, _)| places).sum(),
    moves: walks.into_iter().filter_map(|(_, regraft_move)| regraft_move).collect(),
  })
}

pub(crate) struct Proposed {
  pub(crate) moves: Vec<RegraftMove>,
  pub(crate) places: usize,
}

fn best_move(
  walker: &RegraftWalker<'_>,
  graph: &Graph,
  pruned: GraphEdgeKey,
  params: WalkParams,
  min_gain: f64,
  cancel: &dyn Cancel,
) -> Result<(usize, Option<RegraftMove>), Report> {
  if !prunable(graph, pruned)? {
    return Ok((0, None));
  }
  let scores = walker.scores(pruned, params, cancel)?;
  let places = scores.regrafts.len();
  Ok((places, best_of(graph, pruned, &scores, min_gain)?))
}

fn best_of(
  graph: &Graph,
  pruned: GraphEdgeKey,
  scores: &WalkScores,
  min_gain: f64,
) -> Result<Option<RegraftMove>, Report> {
  let Some(start) = scores.regrafts.iter().find(|regraft| regraft.radius == 0) else {
    return Ok(None);
  };
  let optimized_home = scores
    .optimized
    .iter()
    .filter(|regraft| regraft.radius == 0)
    .map(|regraft| regraft.log_lh)
    .fold(start.log_lh, f64::max);
  let Some(best) = scores
    .optimized
    .iter()
    .filter(|regraft| regraft.radius > 0)
    .max_by(|a, b| a.log_lh.total_cmp(&b.log_lh))
  else {
    return Ok(None);
  };
  if best.log_lh <= optimized_home + min_gain {
    return Ok(None);
  }
  let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
  let (target_parent, target_child) = graph.edge_endpoints(best.edge)?;
  let (mut footprint, _) = path_nodes(graph, parent, target_child)?;
  footprint.extend(neighbours(graph, parent)?);
  footprint.insert(target_parent);
  footprint.insert(subtree_root);
  Ok(Some(RegraftMove {
    pruned,
    regraft: *best,
    gain: best.log_lh - start.log_lh,
    topology_gain: best.log_lh - optimized_home,
    footprint,
    subtree_root,
  }))
}

pub(crate) fn non_overlapping(graph: &Graph, mut moves: Vec<RegraftMove>) -> Result<Vec<RegraftMove>, Report> {
  moves.sort_by(|a, b| b.topology_gain.total_cmp(&a.topology_gain));
  let mut chosen = vec![];
  let mut occupied = BTreeSet::new();
  let mut roots = BTreeSet::new();
  let mut ancestors_of_roots = BTreeSet::new();
  for candidate in moves {
    if !candidate.footprint.is_disjoint(&occupied) || ancestors_of_roots.contains(&candidate.subtree_root) {
      continue;
    }
    let path = ancestors(graph, candidate.subtree_root)?;
    if path.iter().any(|node| roots.contains(node)) {
      continue;
    }
    occupied.extend(candidate.footprint.iter().copied());
    roots.insert(candidate.subtree_root);
    ancestors_of_roots.extend(path);
    chosen.push(candidate);
  }
  Ok(chosen)
}

#[cfg(test)]
pub(crate) fn apply_moves(
  graph: &mut Graph,
  branch_lengths: &mut EdgeMap<f64>,
  moves: &[RegraftMove],
) -> Result<(), Report> {
  for regraft_move in moves {
    crate::partition::marginal::sparse::walk::apply_regraft(
      graph,
      branch_lengths,
      regraft_move.pruned,
      &regraft_move.regraft,
    )?;
  }
  Ok(())
}

#[derive(Clone, Debug)]
pub(crate) struct RegraftMove {
  pub(crate) pruned: GraphEdgeKey,
  pub(crate) regraft: Regraft,
  pub(crate) gain: f64,
  pub(crate) topology_gain: f64,
  pub(crate) footprint: BTreeSet<GraphNodeKey>,
  subtree_root: GraphNodeKey,
}

pub(crate) fn path_nodes(
  graph: &Graph,
  a: GraphNodeKey,
  b: GraphNodeKey,
) -> Result<(BTreeSet<GraphNodeKey>, GraphNodeKey), Report> {
  let from_a = ancestors(graph, a)?;
  let from_b = ancestors(graph, b)?;
  let shared: BTreeSet<GraphNodeKey> = from_a.iter().copied().collect::<BTreeSet<_>>();
  let meet = from_b
    .iter()
    .position(|node| shared.contains(node))
    .unwrap_or(from_b.len() - 1);
  let top = from_b[meet];
  let mut path: BTreeSet<GraphNodeKey> = from_b[..=meet].iter().copied().collect();
  path.extend(from_a.iter().copied().take_while(|&node| node != top));
  Ok((path, top))
}

fn neighbours(graph: &Graph, node: GraphNodeKey) -> Result<Vec<GraphNodeKey>, Report> {
  let mut nodes = graph
    .children_keys_of(
      graph
        .get_node(node)
        .ok_or_else(|| make_internal_report!("Node {node} is not in the graph"))?,
    )
    .map(|(child, _)| child)
    .collect::<Vec<_>>();
  if let Some((parent, _)) = graph.node_parent(node)? {
    nodes.push(parent);
  }
  Ok(nodes)
}

fn ancestors(graph: &Graph, node: GraphNodeKey) -> Result<Vec<GraphNodeKey>, Report> {
  let mut path = vec![node];
  let mut current = node;
  while let Some((parent, _)) = graph.node_parent(current)? {
    path.push(parent);
    current = parent;
  }
  Ok(path)
}
