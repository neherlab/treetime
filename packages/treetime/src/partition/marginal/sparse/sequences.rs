use crate::cancel::Cancel;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::reconstruct::parsimony_seq;
use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeState};
use eyre::Report;
use std::sync::Arc;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::schedule_scan::PerEdge;
use treetime_primitives::Seq;
use treetime_utils::make_internal_report;

pub(crate) fn fitch_node_sequences(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  node_states: &NodeMap<SparseNodeState>,
  cancel: &dyn Cancel,
) -> Result<NodeMap<Arc<Seq>>, Report> {
  let inheritance = &partition.inheritance;
  let nodes = node_states.iter().map(|(key, node)| (key, &node.sequence)).collect();
  let edges = partition.obs_edges.iter().collect();
  let outputs = schedule.scan_down(
    inheritance.join_parent_edge(schedule, nodes, edges),
    |key, (sequence, edge_obs), parents: PerEdge<Option<Arc<Seq>>>| {
      cancel.check()?;
      let Some(sequence) = sequence else {
        return Ok((None, None));
      };
      let keeps_sequence = inheritance.children(schedule, key).next().is_none() && !sequence.is_empty();
      let parent = inheritance.parent_message(schedule, key, &parents)?;
      let sequence = match (edge_obs, parent) {
        (Some(_), Some(_)) if keeps_sequence => Arc::clone(sequence),
        (Some(edge_obs), Some((_, _, parent_sequence))) => {
          let rebuilt = parsimony_seq(
            (**parent_sequence).clone(),
            edge_obs,
            &partition.obs_nodes[&key],
            &partition.alphabet,
          );
          if **sequence == rebuilt {
            Arc::clone(sequence)
          } else {
            Arc::new(rebuilt)
          }
        },
        (None, None) if sequence.is_empty() => Arc::new(partition.root_sequence.clone()),
        (None, None) => Arc::clone(sequence),
        _ => {
          return Err(make_internal_report!(
            "Sparse sequence pass received an inconsistent parent edge and parent sequence at node {key}"
          ));
        },
      };
      Ok((Some(Arc::clone(&sequence)), Some(sequence)))
    },
  )?;
  Ok(
    outputs
      .into_map()
      .into_iter()
      .filter_map(|(key, sequence)| sequence.map(|sequence| (key, sequence)))
      .collect(),
  )
}

/// The Fitch sequence of node `key`, as `fn fitch_node_sequences()` builds it: its own sequence if it is a root or a
/// leaf with a sequence of its own, and else that of its parent with the events of its edge applied, replayed from the
/// nearest such node up its path
pub(crate) fn fitch_sequence(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  node_states: &NodeMap<SparseNodeState>,
  key: GraphNodeKey,
) -> Result<Arc<Seq>, Report> {
  let inheritance = &partition.inheritance;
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
      Some(_)
        if let Some(sequence) = own(current).filter(|_| inheritance.children(schedule, current).next().is_none()) =>
      {
        break Arc::clone(sequence);
      },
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
  path
    .iter()
    .rev()
    .try_fold((*base).clone(), |sequence, &(key, edge)| {
      let obs = partition
        .obs_nodes
        .get(key)
        .ok_or_else(|| make_internal_report!("Node {key} has no sequence observation"))?;
      let edge_obs = partition.obs_edges.get(edge).unwrap_or(&no_events);
      Ok(parsimony_seq(sequence, edge_obs, obs, &partition.alphabet))
    })
    .map(Arc::new)
}
