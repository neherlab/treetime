use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::reconstruct::parsimony_seq;
use crate::partition::marginal::sparse::sequences::fitch_sequence;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::SparseNodeObs;
use crate::seq::composition::Composition;
use crate::seq::find_char_ranges::find_letter_ranges;
use crate::seq::indel::compute_node_ranges;
use eyre::Report;
use itertools::{Itertools, izip};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;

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
    reconstruction.partition.obs_nodes_mut().insert(node_key, obs);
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
  let alphabet = &partition.alphabet;
  let children = child_keys.iter().map(|key| &partition.obs_nodes()[key]).collect_vec();
  let child_non_chars = children.iter().map(|child| &child.ranges.non_char).collect_vec();
  let child_gaps = children.iter().map(|child| &child.ranges.gaps).collect_vec();
  let unknown = compute_node_ranges(&child_non_chars, &child_gaps).unknown;

  let mut obs = SparseNodeObs::empty(alphabet);
  obs.ranges = ObservationRanges::new(unknown, vec![]);
  let parent_sequence = fitch_sequence(
    partition,
    &GraphSchedule::new(graph)?,
    graph.get_source_node_key(edge_key)?,
  )?;
  let sequence = parsimony_seq(
    (*parent_sequence).clone(),
    &partition.obs_edges()[&edge_key],
    &obs,
    alphabet,
  );
  obs.ranges.set_gaps(find_letter_ranges(&sequence, alphabet.gap()));
  obs.composition = Composition::with_seq(&sequence, alphabet);
  Ok(obs)
}
