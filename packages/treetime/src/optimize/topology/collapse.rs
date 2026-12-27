use crate::branch_lengths::one_mutation;
use crate::partition::assembly::AlignmentGroup;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::alignment_indels::{chain_into_child, sparse_alignment_groups};
use crate::partition::set::PartitionSet;
use eyre::Report;
use itertools::Itertools;
use log::debug;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;

const SHORT_BRANCH_MUTATIONS: f64 = 0.1;

pub(crate) fn collapse_short_internal_edges(
  graph: &mut Graph,
  mut partitions: PartitionSet,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  keeps_node: impl Fn(GraphNodeKey) -> bool,
) -> Result<CollapsedShortEdges, Report> {
  let total_length = partitions.total_length();
  let threshold = if total_length > 0 {
    SHORT_BRANCH_MUTATIONS * one_mutation(total_length)
  } else {
    0.0
  };
  let schedule = GraphSchedule::new(graph)?;
  let short_edges: Vec<GraphEdgeKey> = schedule
    .postorder()
    .iter()
    .filter(|&&node_key| !graph.is_leaf(node_key) && !keeps_node(node_key))
    .flat_map(|&node_key| schedule.parents(node_key).iter().map(|&(_, edge_key)| edge_key))
    .filter(|&edge_key| branch_lengths[&edge_key].unwrap_or(0.0) < threshold)
    .map(|edge_key| -> Result<_, Report> { Ok((!changes_state(graph, &partitions, edge_key)?).then_some(edge_key)) })
    .flatten_ok()
    .try_collect()?;
  if short_edges.is_empty() {
    return Ok(CollapsedShortEdges {
      partitions,
      count: 0,
      threshold,
    });
  }

  let sparse = partitions.sparse_mut();
  let groups = sparse_alignment_groups(sparse)?;
  for &edge_key in &short_edges {
    collapse_edge(graph, sparse, &groups, edge_key, branch_lengths)?;
  }
  debug!(
    "Collapsed {} internal edges shorter than {threshold} without a state change",
    short_edges.len()
  );
  graph.build()?;
  Ok(CollapsedShortEdges {
    partitions: partitions.reconcile_node_states(graph),
    count: short_edges.len(),
    threshold,
  })
}

pub(crate) fn collapse_edge(
  graph: &mut Graph,
  sparse: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  edge_key: GraphEdgeKey,
  branch_lengths: &mut EdgeMap<Option<f64>>,
) -> Result<(), Report> {
  let target_node_key = graph.get_target_node_key(edge_key)?;

  let removed_bl = branch_lengths[&edge_key];
  let (_, removed_edge, new_edges) = graph.collapse_edge(edge_key)?;

  for new_edge in &new_edges {
    let new_edge_key = *new_edge;

    if let (Some(bl1), Some(bl2)) = (removed_bl, branch_lengths[&new_edge_key]) {
      branch_lengths.insert(new_edge_key, Some(bl1 + bl2));
    }

    let child_key = graph.get_target_node_key(new_edge_key)?;
    for group in groups {
      chain_into_child(group, sparse, edge_key, new_edge_key, child_key)?;
    }
  }

  for reconstruction in sparse.iter_mut() {
    let removed = reconstruction.partition.obs_nodes.remove(target_node_key);
    // A gapless internal node already reports the intersection of its children's
    // missing ranges. Bypassing it cannot change the surviving parent's mask.
    if new_edges.is_empty() || removed.is_some_and(|obs| !obs.ranges.gaps.is_empty()) {
      reconstruction
        .partition
        .refresh_unknown_upwards(graph, removed_edge.source())?;
    }
    reconstruction.partition.obs_edges.remove(edge_key);
    reconstruction.edges.estimates.remove(edge_key);
  }

  branch_lengths.remove(edge_key);

  Ok(())
}

pub(crate) struct CollapsedShortEdges {
  pub partitions: PartitionSet,
  pub count: usize,
  pub threshold: f64,
}

fn changes_state(graph: &Graph, partitions: &PartitionSet, edge_key: GraphEdgeKey) -> Result<bool, Report> {
  partitions
    .iter()
    .map(|partition| -> Result<bool, Report> {
      let carries_substitution = partition.edge_sub_count(graph, edge_key)?.is_none_or(|count| count > 0);
      Ok(carries_substitution || !partition.edge_indels(edge_key).is_empty())
    })
    .process_results(|mut changes| changes.any(|changes| changes))
}
