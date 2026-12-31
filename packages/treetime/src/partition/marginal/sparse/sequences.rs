use crate::partition::history::{DeletedStates, EdgeEdits, EditPath};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::reconstruct::mark_unknown;
use eyre::Report;
use std::sync::Arc;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::Seq;
use treetime_utils::{make_error, make_internal_error, make_internal_report};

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

/// Like [`fitch_sequence`], but walks parent pointers directly on `graph` in O(depth) instead of
/// building a full O(N) `GraphSchedule`, then replays ancestral edits onto a cloned root sequence
/// in O(L) and returns the owned `Seq`.
pub(crate) fn fitch_sequence_in_graph(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  key: GraphNodeKey,
) -> Result<Seq, Report> {
  let inheritance = partition.inheritance();
  let mut edits = Vec::new();
  let mut current = key;
  let max_steps = graph.num_nodes();
  let mut steps = 0_usize;
  loop {
    let node = graph
      .get_node(current)
      .ok_or_else(|| make_internal_report!("Node {current} not found in graph"))?;
    let mut carrying = node.inbound().iter().copied().filter(|&edge| inheritance.carries(edge));
    let parent_edge = match (carrying.next(), carrying.next()) {
      (Some(edge), None) => edge,
      (None, None) => break,
      (Some(_), Some(_)) => {
        let count = node.inbound().iter().filter(|&&edge| inheritance.carries(edge)).count();
        return make_error!(
          "Node {current} has {count} parents that pass on sites, but every site has one parent"
        );
      },
      (None, Some(_)) => return make_internal_error!("Node {current} has a second carrying parent but no first"),
    };
    steps += 1;
    if steps > max_steps {
      return make_internal_error!("Cycle detected while walking ancestors of node {key}");
    }
    if !partition.obs_nodes().contains_key(current) {
      return Err(make_internal_report!("Node {current} has no sequence observation"));
    }
    let edge_obs = partition
      .obs_edges()
      .get(parent_edge)
      .ok_or_else(|| make_internal_report!("Edge {parent_edge} carries sites but has no observation"))?;
    let edit = EdgeEdits::fitch(edge_obs, &partition.alphabet);
    if !edit.subs.is_empty() || !edit.indels.is_empty() {
      edits.push(edit);
    }
    current = graph.get_source_node_key(parent_edge)?;
  }
  edits.reverse();

  let mut sequence = partition.root_sequence().clone();
  for edit in &edits {
    edit.apply(&mut sequence);
  }
  let is_leaf = graph
    .get_node(key)
    .is_none_or(|node| !node.outbound().iter().any(|&edge| inheritance.carries(edge)));
  if is_leaf {
    sequence = mark_unknown(sequence, &partition.obs_nodes()[&key], &partition.alphabet);
  }
  Ok(sequence)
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
