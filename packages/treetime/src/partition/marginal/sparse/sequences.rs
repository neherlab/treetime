use crate::partition::history::{EdgeEdits, EditPath};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::reconstruct::mark_unknown;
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
  let no_events = SparseEdgeObs::default();
  let path = EditPath::new(&partition.inheritance, schedule, key, |child, id| {
    if !partition.obs_nodes.contains_key(child) {
      return Err(make_internal_report!("Node {child} has no sequence observation"));
    }
    Ok(EdgeEdits::fitch(
      partition.obs_edges.get(id).unwrap_or(&no_events),
      &partition.alphabet,
    ))
  })?;
  let mut sequence = path.replay(partition.root_sequence.clone());
  if partition.inheritance.children(schedule, key).next().is_none() {
    sequence = mark_unknown(sequence, &partition.obs_nodes[&key], &partition.alphabet);
  }
  Ok(Arc::new(sequence))
}
