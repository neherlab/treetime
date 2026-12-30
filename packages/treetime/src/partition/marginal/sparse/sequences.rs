use crate::partition::history::{DeletedStates, EdgeEdits, EditPath};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::reconstruct::mark_unknown;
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
  let mut sequence = fitch_path(partition, schedule, key)?.replay(partition.root_sequence().clone());
  if partition.inheritance().children(schedule, key).next().is_none() {
    sequence = mark_unknown(sequence, &partition.obs_nodes()[&key], &partition.alphabet);
  }
  Ok(Arc::new(sequence))
}

pub(crate) fn fitch_states_through_deletions(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  key: GraphNodeKey,
) -> Result<DeletedStates, Report> {
  Ok(fitch_path(partition, schedule, key)?.replay_through_deletions(partition.root_sequence().clone()))
}

pub(crate) fn likelihood_keys(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  states: Option<&PathStates<'_>>,
  key: GraphNodeKey,
  mut keys: Seq,
) -> Result<Seq, Report> {
  let gap = partition.alphabet.gap();
  let mut gapped: Vec<(usize, usize)> = vec![];
  for (pos, &state) in keys.iter().enumerate() {
    if state != gap {
      continue;
    }
    match gapped.last_mut() {
      Some((_, end)) if *end == pos => *end = pos + 1,
      _ => gapped.push((pos, pos + 1)),
    }
  }
  if gapped.is_empty() {
    return Ok(keys);
  }
  let built;
  let states = if let Some(states) = states {
    states
  } else {
    built = PathStates::new(partition, schedule)?;
    &built
  };
  states
    .node(key)
    .for_each_ancestral_state(&gapped, &mut |pos, state| keys[pos] = state);
  Ok(keys)
}

fn fitch_path<'a>(
  partition: &'a PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  key: GraphNodeKey,
) -> Result<EditPath<'a>, Report> {
  EditPath::new(partition.inheritance(), schedule, key, |child, id| {
    if !partition.obs_nodes().contains_key(child) {
      return Err(make_internal_report!("Node {child} has no sequence observation"));
    }
    Ok(EdgeEdits::fitch(
      partition
        .obs_edges()
        .get(id)
        .ok_or_else(|| make_internal_report!("Edge {id} carries sites but has no observation"))?,
      &partition.alphabet,
    ))
  })
}
