use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::reconstruct::{apply_edge_events, mark_unknown};
use crate::partition::storage::sparse::SparseEdgeObs;
use eyre::Report;
use std::sync::Arc;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::Seq;
use treetime_utils::make_internal_report;

pub(crate) fn fitch_sequence(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  key: GraphNodeKey,
) -> Result<Arc<Seq>, Report> {
  let inheritance = &partition.inheritance;
  let is_leaf = |key: GraphNodeKey| inheritance.children(schedule, key).next().is_none();
  let mut path = Vec::new();
  let mut current = key;
  let base = loop {
    match inheritance.sole_parent(schedule, current)? {
      None => break partition.root_sequence.clone(),
      Some((parent, edge)) => {
        path.push((current, edge));
        current = parent;
      },
    }
  };
  let no_events = SparseEdgeObs::default();
  let sequence = path.iter().rev().try_fold(base, |sequence, &(key, edge)| {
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
