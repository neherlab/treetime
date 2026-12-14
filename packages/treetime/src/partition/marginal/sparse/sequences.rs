use crate::cancel::Cancel;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::reconstruct::{apply_edge_events, mark_unknown};
use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeState};
use eyre::Report;
use std::sync::Arc;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::Seq;
use treetime_utils::make_internal_report;

/// The Fitch sequences of all nodes with a state, as `fn fitch_sequence()` gives them
pub(crate) fn fitch_node_sequences(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  node_states: &NodeMap<SparseNodeState>,
  cancel: &dyn Cancel,
) -> Result<NodeMap<Arc<Seq>>, Report> {
  node_states
    .keys()
    .map(|key| {
      cancel.check()?;
      Ok((key, fitch_sequence(partition, schedule, node_states, key)?))
    })
    .collect()
}

/// The Fitch sequence of node `key`: its own sequence if it is a root or a leaf with a sequence of its own, and else
/// that of its parent with the events of its edge applied, replayed from the nearest such node up its path. An internal
/// node so carries the state it inherits also where no child has data; a leaf keeps its observation: every site it has
/// no data at is unknown, also where its parent's gap reaches it.
pub(crate) fn fitch_sequence(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  node_states: &NodeMap<SparseNodeState>,
  key: GraphNodeKey,
) -> Result<Arc<Seq>, Report> {
  let inheritance = &partition.inheritance;
  let is_leaf = |key: GraphNodeKey| inheritance.children(schedule, key).next().is_none();
  let own = |key: GraphNodeKey| {
    node_states
      .get(key)
      .map(|state| &state.sequence)
      .filter(|sequence| !sequence.is_empty())
  };
  let mut path = Vec::new();
  let mut current = key;
  let base = loop {
    match inheritance.sole_parent(schedule, current)? {
      None => break own(current).map_or_else(|| Arc::new(partition.root_sequence.clone()), Arc::clone),
      Some(_) if let Some(sequence) = own(current).filter(|_| is_leaf(current)) => break Arc::clone(sequence),
      Some((parent, edge)) => {
        path.push((current, edge));
        current = parent;
      },
    }
  };
  if path.is_empty() {
    return Ok(base);
  }
  let no_events = SparseEdgeObs::default();
  let sequence = path.iter().rev().try_fold((*base).clone(), |sequence, &(key, edge)| {
    if !partition.obs_nodes.contains_key(key) {
      return Err(make_internal_report!("Node {key} has no sequence observation"));
    }
    let edge_obs = partition.obs_edges.get(edge).unwrap_or(&no_events);
    Ok::<_, Report>(apply_edge_events(sequence, edge_obs, &partition.alphabet))
  })?;
  if is_leaf(key) {
    return Ok(Arc::new(mark_unknown(
      sequence,
      &partition.obs_nodes[&key],
      &partition.alphabet,
    )));
  }
  Ok(Arc::new(sequence))
}
