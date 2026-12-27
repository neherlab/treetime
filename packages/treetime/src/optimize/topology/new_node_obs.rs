use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::SparseNodeObs;
use crate::seq::indel::compute_node_ranges;
use eyre::Report;
use itertools::{Itertools, izip};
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
  let new_obs = sparse
    .iter()
    .map(|reconstruction| new_node_obs(graph, reconstruction, edge_key, child_keys))
    .collect::<Result<Vec<_>, Report>>()?;
  for (reconstruction, obs) in izip!(sparse.iter_mut(), new_obs) {
    reconstruction.partition.obs_nodes.insert(node_key, obs);
  }
  Ok(())
}

fn new_node_obs(
  graph: &Graph,
  reconstruction: &SparseReconstruction,
  edge_key: GraphEdgeKey,
  child_keys: &[GraphNodeKey],
) -> Result<SparseNodeObs, Report> {
  let partition = &reconstruction.partition;
  let children = child_keys.iter().map(|key| &partition.obs_nodes[key]).collect_vec();
  let child_non_chars = children.iter().map(|child| &child.ranges.non_char).collect_vec();
  let child_gaps = children.iter().map(|child| &child.ranges.gaps).collect_vec();
  let unknown = compute_node_ranges(&child_non_chars, &child_gaps).unknown;

  // Apply the edge history to the parent's gap runs. Unknown calls mask
  // the inherited history just as they do in a materialized sequence.
  let parent = graph.get_source_node_key(edge_key)?;
  let mut gaps = partition.obs_nodes[&parent].ranges.gaps.clone();
  let mut filled = unknown.clone();
  for event in &partition.obs_edges[&edge_key].indels {
    if event.is_deletion() {
      gaps.push(event.range);
    } else {
      filled.push(event.range);
    }
  }
  gaps.sort_unstable();
  filled.sort_unstable();
  let gaps = range_difference(&gaps, &filled);
  Ok(SparseNodeObs {
    ranges: ObservationRanges::new(unknown, gaps),
    ..Default::default()
  })
}
