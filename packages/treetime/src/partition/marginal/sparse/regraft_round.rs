#![cfg_attr(
  not(test),
  expect(
    dead_code,
    reason = "the optimize loop is the intended caller; until then only the tests use it"
  )
)]

use crate::make_internal_report;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::walk::{Regraft, WalkParams, apply_regraft, prunable, regraft_scores};
use eyre::Report;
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
) -> Result<Vec<RegraftMove>, Report> {
  let mut moves = vec![];
  for pruned in graph.get_edges().map(|edge| edge.key()) {
    if !prunable(graph, pruned)? {
      continue;
    }
    let scores = regraft_scores(parts, graph, branch_lengths, pruned, params)?;
    let Some(start) = scores.regrafts.iter().find(|regraft| regraft.radius == 0) else {
      continue;
    };
    let stay = scores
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
      continue;
    };
    if best.log_lh <= stay + min_gain {
      continue;
    }
    let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
    let (target_parent, target_child) = graph.edge_endpoints(best.edge)?;
    let mut footprint = path_nodes(graph, parent, target_child)?;
    footprint.extend(neighbours(graph, parent)?);
    footprint.insert(target_parent);
    footprint.insert(subtree_root);
    moves.push(RegraftMove {
      pruned,
      regraft: *best,
      gain: best.log_lh - start.log_lh,
      footprint,
      subtree_root,
    });
  }
  Ok(moves)
}

pub(crate) fn non_overlapping(graph: &Graph, mut moves: Vec<RegraftMove>) -> Result<Vec<RegraftMove>, Report> {
  moves.sort_by(|a, b| b.gain.total_cmp(&a.gain));
  let mut chosen: Vec<RegraftMove> = vec![];
  for candidate in moves {
    let mut overlaps = false;
    for other in &chosen {
      if !candidate.footprint.is_disjoint(&other.footprint)
        || touches_subtree(graph, &candidate.footprint, other.subtree_root)?
        || touches_subtree(graph, &other.footprint, candidate.subtree_root)?
      {
        overlaps = true;
        break;
      }
    }
    if !overlaps {
      chosen.push(candidate);
    }
  }
  Ok(chosen)
}

pub(crate) fn apply_moves(
  graph: &mut Graph,
  branch_lengths: &mut EdgeMap<f64>,
  moves: &[RegraftMove],
) -> Result<(), Report> {
  for regraft_move in moves {
    apply_regraft(graph, branch_lengths, regraft_move.pruned, &regraft_move.regraft)?;
  }
  Ok(())
}

#[derive(Clone, Debug)]
pub(crate) struct RegraftMove {
  pub(crate) pruned: GraphEdgeKey,
  pub(crate) regraft: Regraft,
  pub(crate) gain: f64,
  footprint: BTreeSet<GraphNodeKey>,
  subtree_root: GraphNodeKey,
}

fn touches_subtree(graph: &Graph, nodes: &BTreeSet<GraphNodeKey>, subtree_root: GraphNodeKey) -> Result<bool, Report> {
  for &node in nodes {
    if ancestors(graph, node)?.contains(&subtree_root) {
      return Ok(true);
    }
  }
  Ok(false)
}

fn path_nodes(graph: &Graph, a: GraphNodeKey, b: GraphNodeKey) -> Result<BTreeSet<GraphNodeKey>, Report> {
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
  Ok(path)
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
