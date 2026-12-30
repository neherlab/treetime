use crate::alphabet::alphabet::Alphabet;
use crate::partition::assembly::AlignmentGroup;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::alignment_indels::{
  assembled_edge_indels, merge_edge_pair, sparse_alignment_groups, store_edge_indels,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::sequences::fitch_sequence;
use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeObs, SparseNodeState};
use crate::seq::composition::Composition;
use crate::{make_internal_error, make_internal_report};
use eyre::Report;
use itertools::Itertools;
use std::collections::BTreeSet;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::reroot::{EdgeMergeInfo, RerootResult, StemRemovalInfo};
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::Seq;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection_iter;

pub(crate) fn reroot_sparse(
  partitions: Vec<SparseReconstruction>,
  graph: &Graph,
  changes: &RerootResult,
) -> Result<Vec<SparseReconstruction>, Report> {
  let groups = sparse_alignment_groups(&partitions)?;
  let mut partitions = partitions;
  for SparseReconstruction {
    partition, node_states, ..
  } in &mut partitions
  {
    if let Some(info) = &changes.stem_removal {
      remove_stem_root(partition, node_states, info)?;
    }
    split_reroot_edge(partition, changes)?;
  }
  for edge_key in &changes.inverted_edge_keys {
    invert_edge(&mut partitions, &groups, *edge_key)?;
  }
  for SparseReconstruction {
    partition, node_states, ..
  } in &mut partitions
  {
    derive_root_sequence(partition, changes);
    if let Some(info) = &changes.edge_split {
      let root_obs = SparseNodeObs::new(partition.root_sequence(), &partition.alphabet);
      partition.obs_nodes_mut().insert(info.new_node_key, root_obs);
      node_states.insert(info.new_node_key, SparseNodeState::default());
    }
  }
  if let Some(info) = &changes.edge_merge {
    remove_trivial_root(&mut partitions, &groups, info)?;
  }
  let schedule = GraphSchedule::new(graph)?;
  let regrouped = regrouped_nodes(graph, changes);
  for SparseReconstruction { partition, .. } in &mut partitions {
    refresh_internal_obs(partition, &schedule, &regrouped)?;
  }
  Ok(
    partitions
      .into_iter()
      .map(
        |SparseReconstruction {
           partition,
           gtr,
           node_states,
           layout,
           ..
         }| {
          let node_states = reconcile_node_states(&partition, node_states);
          SparseReconstruction::seeded(partition, gtr, node_states).keeping_layout(layout)
        },
      )
      .collect(),
  )
}

fn regrouped_nodes(graph: &Graph, changes: &RerootResult) -> BTreeSet<GraphNodeKey> {
  let split = changes
    .edge_split
    .iter()
    .flat_map(|info| [info.parent_side_edge_key, info.child_side_edge_key]);
  let merged = changes.edge_merge.iter().map(|info| info.merged_edge_key);
  let mut nodes = BTreeSet::new();
  for edge in changes.inverted_edge_keys.iter().copied().chain(split).chain(merged) {
    if let Some(edge) = graph.get_edge(edge) {
      nodes.extend([edge.source(), edge.target()]);
    }
  }
  nodes
}

fn refresh_internal_obs(
  partition: &mut PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  regrouped: &BTreeSet<GraphNodeKey>,
) -> Result<(), Report> {
  let mut missing = NodeMap::new();
  for &key in schedule.postorder() {
    let children = partition
      .inheritance()
      .children(schedule, key)
      .map(|(_, child, _)| child)
      .collect_vec();
    if children.is_empty() {
      missing.insert(key, partition.obs_nodes()[&key].ranges.non_char.clone());
      continue;
    }
    let without_data = range_intersection_iter(children.iter().map(|child| &missing[child])).collect_vec();
    missing.insert(key, without_data.clone());
    if !regrouped.contains(&key) {
      continue;
    }
    let unknown = range_difference(&without_data, &partition.obs_nodes()[&key].ranges.gaps);
    if unknown == partition.obs_nodes()[&key].ranges.unknown {
      continue;
    }
    let mut sequence = (*fitch_sequence(partition, schedule, key)?).clone();
    for &(start, end) in &unknown {
      sequence[start..end].fill(partition.alphabet.unknown());
    }
    let composition = Composition::with_seq(&sequence, &partition.alphabet);
    let obs = partition
      .obs_nodes_mut()
      .get_mut(key)
      .ok_or_else(|| make_internal_report!("Node {key} has no sequence observation after rerooting"))?;
    obs.composition = composition;
    obs.ranges.set_unknown(unknown);
  }
  Ok(())
}

fn split_reroot_edge(partition: &mut PartitionMarginalSparse, changes: &RerootResult) -> Result<(), Report> {
  if let Some(info) = &changes.edge_split {
    let old_edge_data = partition
      .obs_edges_mut()
      .remove(info.old_edge_key)
      .ok_or_else(|| make_internal_report!("Old edge {:?} must exist for split", info.old_edge_key))?;
    partition
      .obs_edges_mut()
      .insert(info.child_side_edge_key, old_edge_data);
    partition
      .obs_edges_mut()
      .insert(info.parent_side_edge_key, SparseEdgeObs::default());
  }
  Ok(())
}

fn invert_edge(
  partitions: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  edge_key: GraphEdgeKey,
) -> Result<(), Report> {
  for SparseReconstruction { partition, .. } in partitions.iter_mut() {
    partition
      .obs_edges_mut()
      .get_mut(edge_key)
      .ok_or_else(|| make_internal_report!("Edge {edge_key:?} must exist on reroot path"))?
      .invert_fitch_subs();
  }
  for group in groups {
    let mut indels = assembled_edge_indels(group, partitions, edge_key)?;
    for indel in &mut indels {
      indel.invert();
    }
    store_edge_indels(group, partitions, edge_key, &indels)?;
  }
  Ok(())
}

fn remove_stem_root(
  partition: &mut PartitionMarginalSparse,
  node_states: &mut NodeMap<SparseNodeState>,
  info: &StemRemovalInfo,
) -> Result<(), Report> {
  let mut stem_edge = partition
    .obs_edges_mut()
    .remove(info.removed_edge_key)
    .ok_or_else(|| make_internal_report!("Stem edge {:?} must exist for removal", info.removed_edge_key))?;
  stem_edge.invert_fitch_subs();
  for indel in &mut stem_edge.indels {
    indel.invert();
  }
  let alphabet = partition.alphabet.clone();
  apply_edge_to_sequence(partition.root_sequence_mut(), &stem_edge, &alphabet);
  partition.obs_nodes_mut().remove(info.removed_node_key);
  node_states.remove(info.removed_node_key);
  Ok(())
}

fn remove_trivial_root(
  partitions: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  info: &EdgeMergeInfo,
) -> Result<(), Report> {
  for SparseReconstruction {
    partition, node_states, ..
  } in partitions.iter_mut()
  {
    for (edge_key, role) in [(info.parent_edge_key, "Parent"), (info.child_edge_key, "Child")] {
      if !partition.obs_edges().contains_key(edge_key) {
        return make_internal_error!("{role} edge {edge_key:?} must exist for merge");
      }
    }
    partition.obs_nodes_mut().remove(info.removed_node_key);
    node_states.remove(info.removed_node_key);
  }
  merge_edge_pair(partitions, groups, info)
}

fn derive_root_sequence(partition: &mut PartitionMarginalSparse, changes: &RerootResult) {
  let alphabet = partition.alphabet.clone();
  for edge_key in changes.inverted_edge_keys.iter().rev() {
    let edge = partition.obs_edges()[edge_key].clone();
    apply_edge_to_sequence(partition.root_sequence_mut(), &edge, &alphabet);
  }
}

fn apply_edge_to_sequence(seq: &mut Seq, edge: &SparseEdgeObs, alphabet: &Alphabet) {
  for sub in edge.fitch_subs() {
    if sub.pos() < seq.len() {
      seq[sub.pos()] = sub.reff();
    }
  }
  for indel in &edge.indels {
    if indel.range.0 < seq.len() && indel.range.1 <= seq.len() {
      if indel.is_deletion() {
        seq[indel.range.0..indel.range.1].copy_from_slice(&indel.seq);
      } else {
        seq[indel.range.0..indel.range.1].fill(alphabet.gap());
      }
    }
  }
}

fn reconcile_node_states(
  partition: &PartitionMarginalSparse,
  node_states: NodeMap<SparseNodeState>,
) -> NodeMap<SparseNodeState> {
  let mut node_states = node_states;
  for key in partition.obs_nodes().keys() {
    node_states.entry(key).or_default();
  }
  node_states.retain(|key, _| partition.obs_nodes().contains_key(key));
  node_states
}
