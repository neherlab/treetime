use crate::make_internal_report;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::SparseNodeObs;
use eyre::Report;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_utils::interval::range_difference::range_difference;

pub(crate) fn insert_new_node_obs(
  graph: &Graph,
  sparse: &mut [SparseReconstruction],
  node_key: GraphNodeKey,
  edge_key: GraphEdgeKey,
  child_keys: &[GraphNodeKey],
) -> Result<(), Report> {
  let parent = graph.get_source_node_key(edge_key)?;
  for reconstruction in sparse {
    let obs = new_node_obs(parent, reconstruction, edge_key, child_keys)?;
    reconstruction.partition.obs_nodes.insert(node_key, obs);
    reconstruction.partition.refresh_unknown_upwards(graph, parent)?;
  }
  Ok(())
}

fn new_node_obs(
  parent: GraphNodeKey,
  reconstruction: &SparseReconstruction,
  edge_key: GraphEdgeKey,
  child_keys: &[GraphNodeKey],
) -> Result<SparseNodeObs, Report> {
  let partition = &reconstruction.partition;
  // Apply the edge history to the parent's gap runs. As in Fitch construction,
  // a node without data keeps the gaps it inherits.
  let parent_obs = partition
    .obs_nodes
    .get(parent)
    .ok_or_else(|| make_internal_report!("Node {parent} has no sequence observation"))?;
  let mut gaps = parent_obs.ranges.gaps.clone();
  let mut inserted = Vec::new();
  for event in &partition.obs_edges[&edge_key].indels {
    if event.is_deletion() {
      gaps.push(event.range);
    } else {
      inserted.push(event.range);
    }
  }
  gaps.sort_unstable();
  inserted.sort_unstable();
  let gaps = range_difference(&gaps, &inserted);

  let unknown = partition.unknown_from_children(child_keys.iter().copied(), &gaps)?;
  Ok(SparseNodeObs {
    ranges: ObservationRanges::new(unknown, gaps),
    ..Default::default()
  })
}
