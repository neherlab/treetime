use crate::edge::GraphEdgeKey;
use crate::graph::Graph;
use crate::key_map::{EdgeMap, NodeMap};
use crate::node::GraphNodeKey;
use crate::node_names::NodeNames;
use crate::schedule::GraphSchedule;
use eyre::{Report, WrapErr};
use itertools::Itertools;
use ordered_float::OrderedFloat;
use std::cmp::Ordering;
use treetime_utils::{make_error, make_report};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct TopologyOrderSpec {
  pub preset: TopologyOrderPreset,
  pub target_order: NodeMap<usize>,
  pub target_aggregate: TopologyOrderTargetAggregate,
}

impl Default for TopologyOrderSpec {
  fn default() -> Self {
    Self {
      preset: TopologyOrderPreset::DescendantCount,
      target_order: NodeMap::new(),
      target_aggregate: TopologyOrderTargetAggregate::Mean,
    }
  }
}

impl TopologyOrderSpec {
  pub fn apply(
    &self,
    graph: &mut Graph,
    names: &NodeNames,
    branch_lengths: &EdgeMap<Option<f64>>,
  ) -> Result<(), Report> {
    let order = if self.preset == TopologyOrderPreset::Keep {
      build_order_unmodified(graph)
    } else {
      let schedule = GraphSchedule::new(graph).wrap_err("When ordering topology")?;
      self.sorted_order(graph, schedule.postorder(), names, branch_lengths)
    }?;

    for node_key in order.outbound_edges.keys() {
      if graph.get_node(node_key).is_none() {
        return make_error!("Node {node_key} disappeared while applying topology order");
      }
    }

    for (node_key, outbound_edges) in order.outbound_edges {
      *graph.node_mut(node_key).outbound_mut() = outbound_edges;
    }
    graph.set_roots_and_leaves(order.roots, order.leaves);
    Ok(())
  }

  pub(crate) fn sorted_order(
    &self,
    graph: &Graph,
    postorder: &[GraphNodeKey],
    names: &NodeNames,
    branch_lengths: &EdgeMap<Option<f64>>,
  ) -> Result<TopologyOrder, Report> {
    let reverse = self.preset.is_reverse();
    match self.preset {
      TopologyOrderPreset::Keep => build_order_unmodified(graph),
      TopologyOrderPreset::DescendantCount | TopologyOrderPreset::DescendantCountReverse => {
        let keys = compute_descendant_counts(graph, postorder);
        build_order(graph, &keys, reverse)
      },
      TopologyOrderPreset::Height | TopologyOrderPreset::HeightReverse => {
        let keys = compute_heights(graph, postorder);
        build_order(graph, &keys, reverse)
      },
      TopologyOrderPreset::Divergence | TopologyOrderPreset::DivergenceReverse => {
        let keys = compute_divergences(graph, postorder, branch_lengths);
        build_order(graph, &keys, reverse)
      },
      TopologyOrderPreset::Label | TopologyOrderPreset::LabelReverse => {
        let keys = compute_labels(graph, postorder, names);
        build_order(graph, &keys, reverse)
      },
      TopologyOrderPreset::TargetOrder | TopologyOrderPreset::TargetOrderReverse => {
        let keys = compute_target_scores(graph, postorder, names, &self.target_order, self.target_aggregate)?;
        build_order(graph, &keys, reverse)
      },
    }
  }
}

#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub enum TopologyOrderPreset {
  Keep,
  #[default]
  DescendantCount,
  DescendantCountReverse,
  Height,
  HeightReverse,
  Divergence,
  DivergenceReverse,
  Label,
  LabelReverse,
  TargetOrder,
  TargetOrderReverse,
}

impl TopologyOrderPreset {
  pub fn is_target_order(self) -> bool {
    matches!(self, Self::TargetOrder | Self::TargetOrderReverse)
  }

  fn is_reverse(self) -> bool {
    matches!(
      self,
      Self::DescendantCountReverse
        | Self::HeightReverse
        | Self::DivergenceReverse
        | Self::LabelReverse
        | Self::TargetOrderReverse
    )
  }
}

fn build_order_unmodified(graph: &Graph) -> Result<TopologyOrder, Report> {
  Ok(TopologyOrder {
    roots: graph.root_keys().to_vec(),
    leaves: graph.leaf_keys().to_vec(),
    outbound_edges: graph
      .get_nodes()
      .map(|node| (node.key(), node.outbound().to_vec()))
      .collect(),
  })
}

fn build_order<K: Ord>(graph: &Graph, keys: &NodeMap<K>, reverse: bool) -> Result<TopologyOrder, Report> {
  let compare = |a: &GraphNodeKey, b: &GraphNodeKey| -> Ordering {
    let ord = keys[a].cmp(&keys[b]);
    if reverse { ord.reverse() } else { ord }
  };

  let sort_node_keys = |node_keys: &[GraphNodeKey]| -> Vec<GraphNodeKey> {
    node_keys
      .iter()
      .copied()
      .enumerate()
      .sorted_by(|(pos_a, a), (pos_b, b)| compare(a, b).then(pos_a.cmp(pos_b)))
      .map(|(_, key)| key)
      .collect_vec()
  };

  let sort_edge_keys = |edge_keys: &[GraphEdgeKey]| -> Vec<GraphEdgeKey> {
    edge_keys
      .iter()
      .copied()
      .enumerate()
      .sorted_by(|(pos_a, a), (pos_b, b)| {
        let target_a = graph.get_target_node_key(*a);
        let target_b = graph.get_target_node_key(*b);
        match (target_a, target_b) {
          (Ok(ta), Ok(tb)) => compare(&ta, &tb).then(pos_a.cmp(pos_b)),
          _ => pos_a.cmp(pos_b),
        }
      })
      .map(|(_, key)| key)
      .collect_vec()
  };

  Ok(TopologyOrder {
    roots: sort_node_keys(graph.root_keys()),
    leaves: sort_node_keys(graph.leaf_keys()),
    outbound_edges: graph
      .get_nodes()
      .map(|node| (node.key(), sort_edge_keys(node.outbound())))
      .collect(),
  })
}

#[derive(Debug, Eq, PartialEq)]
pub(crate) struct TopologyOrder {
  roots: Vec<GraphNodeKey>,
  leaves: Vec<GraphNodeKey>,
  outbound_edges: NodeMap<Vec<GraphEdgeKey>>,
}

fn compute_descendant_counts(graph: &Graph, postorder: &[GraphNodeKey]) -> NodeMap<usize> {
  let mut counts = NodeMap::new();
  for &node_key in postorder {
    let node = &graph[node_key];
    let child_keys = graph.children_keys_of(node).map(|(key, _)| key).collect_vec();
    let count = if child_keys.is_empty() {
      1
    } else {
      child_keys.iter().map(|ck| counts[ck]).sum()
    };
    counts.insert(node_key, count);
  }
  counts
}

fn compute_heights(graph: &Graph, postorder: &[GraphNodeKey]) -> NodeMap<usize> {
  let mut heights = NodeMap::new();
  for &node_key in postorder {
    let node = &graph[node_key];
    let child_keys = graph.children_keys_of(node).map(|(key, _)| key).collect_vec();
    let height = child_keys.iter().map(|ck| heights[ck] + 1).max().unwrap_or(0);
    heights.insert(node_key, height);
  }
  heights
}

fn compute_divergences(
  graph: &Graph,
  postorder: &[GraphNodeKey],
  branch_lengths: &EdgeMap<Option<f64>>,
) -> NodeMap<OrderedFloat<f64>> {
  let mut divergences: NodeMap<OrderedFloat<f64>> = NodeMap::new();
  for &node_key in postorder {
    let node = &graph[node_key];
    let divergence = graph
      .children_of(node)
      .map(|(child, edge)| {
        let child_key = child.key();
        let edge_len = branch_lengths[&edge.key()].unwrap_or(0.0);
        divergences[&child_key].0 + edge_len
      })
      .reduce(f64::max)
      .unwrap_or(0.0);
    divergences.insert(node_key, OrderedFloat(divergence));
  }
  divergences
}

fn compute_labels(graph: &Graph, postorder: &[GraphNodeKey], names: &NodeNames) -> NodeMap<String> {
  let mut labels: NodeMap<String> = graph
    .get_leaves()
    .map(|node| (node.key(), names[node.key()].to_owned()))
    .collect();
  for &node_key in postorder {
    let node = &graph[node_key];
    if let Some(label) = graph.children_keys_of(node).map(|(key, _)| labels[&key].clone()).min() {
      labels.insert(node_key, label);
    }
  }
  labels
}

fn compute_target_scores(
  graph: &Graph,
  postorder: &[GraphNodeKey],
  names: &NodeNames,
  target_order: &NodeMap<usize>,
  aggregate: TopologyOrderTargetAggregate,
) -> Result<NodeMap<TargetScore>, Report> {
  if target_order.is_empty() {
    return make_error!("When ordering topology: target-order mode requires a non-empty target order");
  }

  validate_target_order(graph, names, target_order)?;

  match aggregate {
    TopologyOrderTargetAggregate::Mean => compute_target_scores_mean(graph, postorder, target_order),
    TopologyOrderTargetAggregate::Median => compute_target_scores_median(graph, postorder, target_order),
  }
}

#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub enum TopologyOrderTargetAggregate {
  #[default]
  Mean,
  Median,
}

fn compute_target_scores_mean(
  graph: &Graph,
  postorder: &[GraphNodeKey],
  target_order: &NodeMap<usize>,
) -> Result<NodeMap<TargetScore>, Report> {
  let mut scores: NodeMap<TargetScore> = NodeMap::new();
  for &node_key in postorder {
    let node = &graph[node_key];
    let child_keys = graph.children_keys_of(node).map(|(key, _)| key).collect_vec();
    let score = if child_keys.is_empty() {
      let pos = target_position(target_order, node_key)?;
      TargetScore {
        numerator: position_u64(pos),
        denominator: 1,
      }
    } else {
      TargetScore {
        numerator: checked_sum(child_keys.iter().map(|ck| scores[ck].numerator))?,
        denominator: checked_sum(child_keys.iter().map(|ck| scores[ck].denominator))?,
      }
    };
    scores.insert(node_key, score);
  }
  Ok(scores)
}

fn compute_target_scores_median(
  graph: &Graph,
  postorder: &[GraphNodeKey],
  target_order: &NodeMap<usize>,
) -> Result<NodeMap<TargetScore>, Report> {
  let mut positions: NodeMap<Vec<usize>> = NodeMap::new();
  let mut scores = NodeMap::new();
  for &node_key in postorder {
    let node = &graph[node_key];
    let child_keys = graph.children_keys_of(node).map(|(key, _)| key).collect_vec();
    let pos = if child_keys.is_empty() {
      vec![target_position(target_order, node_key)?]
    } else {
      child_keys
        .iter()
        .flat_map(|ck| positions[ck].iter().copied())
        .sorted_unstable()
        .collect_vec()
    };
    let score = median_score(&pos)?;
    scores.insert(node_key, score);
    positions.insert(node_key, pos);
  }
  Ok(scores)
}

#[expect(clippy::integer_division, reason = "integer division is the intended floor division")]
fn median_score(sorted_positions: &[usize]) -> Result<TargetScore, Report> {
  let n = sorted_positions.len();
  let midpoint = n / 2;
  Ok(if n.is_multiple_of(2) {
    TargetScore {
      numerator: checked_sum([
        position_u64(sorted_positions[midpoint - 1]),
        position_u64(sorted_positions[midpoint]),
      ])?,
      denominator: 2,
    }
  } else {
    TargetScore {
      numerator: position_u64(sorted_positions[midpoint]),
      denominator: 1,
    }
  })
}

fn checked_sum(terms: impl IntoIterator<Item = u64>) -> Result<u64, Report> {
  terms
    .into_iter()
    .try_fold(0_u64, u64::checked_add)
    .ok_or_else(|| make_report!("When ordering topology: the sum of target positions exceeds the 64-bit range"))
}

#[expect(
  clippy::as_conversions,
  reason = "usize has at most 64 bits on every supported target, so it widens into u64 without loss"
)]
const fn position_u64(position: usize) -> u64 {
  position as u64
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct TargetScore {
  numerator: u64,
  denominator: u64,
}

impl Ord for TargetScore {
  fn cmp(&self, other: &Self) -> Ordering {
    (u128::from(self.numerator) * u128::from(other.denominator))
      .cmp(&(u128::from(other.numerator) * u128::from(self.denominator)))
  }
}

impl PartialOrd for TargetScore {
  fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
    Some(self.cmp(other))
  }
}

fn validate_target_order(graph: &Graph, names: &NodeNames, target_order: &NodeMap<usize>) -> Result<(), Report> {
  match graph
    .get_leaves()
    .map(|leaf| leaf.key())
    .find(|key| !target_order.contains_key(key))
  {
    Some(key) => make_error!(
      "When validating target order: leaf '{}' is absent from target order",
      &names[key]
    ),
    None => Ok(()),
  }
}

fn target_position(target_order: &NodeMap<usize>, key: GraphNodeKey) -> Result<usize, Report> {
  target_order
    .get(key)
    .copied()
    .ok_or_else(|| make_report!("When ordering topology by target order: leaf {key} is absent from target order"))
}
