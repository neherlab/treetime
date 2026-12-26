use crate::alphabet::alphabet::Alphabet;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::normalize::{forward_log_lh_add_normalization, forward_log_lh_remove_child};
use crate::partition::marginal::shared::update::MarginalForward;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, CandidateSites, SiteSlot};
use crate::partition::marginal::sparse::message::{
  Factor, GroupSpec, combine_messages, divide_out_site, group_specs, normalize_1d_inplace, propagate_inherited,
};
use crate::partition::marginal::sparse::partition::SparsePasses;
use crate::partition::marginal::sparse::path_states::Change;
use crate::partition::marginal::sparse::reconstruct::fixed_map_changes;
use crate::partition::storage::sparse::{
  FixedProfiles, PartialGroup, PartialGroups, SparseEdgeBackward, SparseEdgeForward, SparseNodeObs, SparseNodeState,
  SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::Itertools;
use ndarray::aview_mut1;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule_scan::{NodeEdgeMaps, PerEdge};
use treetime_primitives::{AsciiTable, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_report;

pub(super) fn run(
  pass: &SparsePasses<'_>,
  node_states: NodeMap<SparseNodeState>,
  backward: &EdgeMap<SparseEdgeBackward>,
) -> Result<MarginalForward<SparseNodeState, SparseEdgeForward, Vec<Sub>>, Report> {
  let schedule = &pass.schedule;
  let inheritance = &pass.partition.inheritance;
  let outputs = schedule.scan_down(
    inheritance.join_parent_edge(schedule, node_states, backward.iter().collect()),
    |key, (node, backward), parents: PerEdge<Option<SparseForwardOutput>>| {
      let Some(node) = node else {
        return Ok((None, None));
      };
      let parent = inheritance.parent_message(schedule, key, &parents)?;
      let (output, message) = forward_node(
        pass,
        key,
        node,
        backward,
        parent.map(|(parent_key, edge_key, parent)| (parent_key, edge_key, &parent.0)),
      )?;
      Ok((Some(output), Some(message)))
    },
  )?;
  let NodeEdgeMaps { nodes, edges } = inheritance.split_parent_edge(schedule, outputs.unwrap_present().into_map()?)?;

  let mut forward = EdgeMap::new();
  let mut estimates = EdgeMap::new();
  for (edge_key, out) in edges {
    forward.insert(edge_key, out.messages);
    estimates.insert(edge_key, out.subs_ml);
  }
  Ok(MarginalForward {
    node_states: nodes,
    forward,
    estimates,
  })
}

fn forward_node(
  pass: &SparsePasses<'_>,
  key: GraphNodeKey,
  mut node: SparseNodeState,
  backward: Option<&SparseEdgeBackward>,
  parent: Option<(GraphNodeKey, GraphEdgeKey, &SparseNodeState)>,
) -> Result<(SparseForwardOutput, SparseForwardOutput), Report> {
  pass.cancel.check()?;
  let partition = pass.partition;
  let edge = match (backward, parent) {
    (Some(backward), Some((parent_key, edge_key, parent))) => {
      Some(edge(pass, key, parent_key, edge_key, &mut node, backward, parent)?)
    },
    (None, None) => {
      node.map_changes = fixed_map_changes(
        &node,
        &pass.counts.states.frame(key),
        partition,
        &partition.obs_nodes[&key].ranges.non_char,
      )?;
      None
    },
    _ => {
      return Err(make_internal_report!(
        "Sparse marginal forward pass received an inconsistent parent edge and parent message at node {key}"
      ));
    },
  };
  let output = Arc::new((node, edge.into_iter().collect()));
  Ok((Arc::clone(&output), output))
}

fn edge(
  pass: &SparsePasses<'_>,
  key: GraphNodeKey,
  parent_key: GraphNodeKey,
  edge_key: GraphEdgeKey,
  node: &mut SparseNodeState,
  backward: &SparseEdgeBackward,
  parent: &SparseNodeState,
) -> Result<SparseEdgeForwardOut, Report> {
  let partition = pass.partition;
  let gtr = pass.gtr;
  let alphabet = &partition.alphabet;
  let obs = &partition.obs_nodes[&key];
  let edge_obs = &partition.obs_edges[&edge_key];
  let parent_obs = &partition.obs_nodes[&parent_key];

  let own = pass.counts.states.frame(key);
  let changes = pass.counts.states.changes(edge_key);
  let composition = pass.counts.observed(key);
  let sites = edge_sites(changes, &parent.profile, backward, &obs.ranges.non_char);
  let msg_to_child = compute_msg_to_child(pass, &sites, key, &parent.profile, backward)?;

  let branch_length = fix_branch_length(partition.total_length, pass.branch_lengths[&edge_key]);
  let transition = gtr.expQt(branch_length);
  let msg_from_parent = propagate_inherited(&transition, &msg_to_child, &backward.origins);
  let messages = [&msg_from_parent, &backward.msg_to_parent];
  // Division already split the groups at every change of subtree profile
  // and removed exactly these explicit sites. Propagation preserves counts.
  let groups = msg_from_parent.partial.iter().enumerate().map(|(index, group)| {
    let child = backward.msg_to_parent.group_at(group.ranges[0].0);
    let spec = GroupSpec {
      ranges: group.ranges.to_vec(),
      factors: match child {
        Some(i) => vec![(0, Factor::Group(index)), (1, Factor::Group(i))],
        None => vec![(0, Factor::Group(index))],
      },
      force_keep: child.is_some() || range_contains(&backward.origins, group.ranges[0].0),
    };
    let counts = alphabet.canonical().map(|c| group.fixed[c].count).collect();
    Ok((spec, counts))
  });
  let profile = combine_messages(composition, &messages, &sites, alphabet, None, groups)?;
  node.profile = profile;
  node.map_changes = fixed_map_changes(node, &own, partition, &obs.ranges.non_char)?;
  let subs_ml = compute_ml_subs_for_nodes(alphabet, changes, parent, parent_obs, node, obs)?;

  let messages = SparseEdgeForward {
    msg_to_child,
    #[cfg(test)]
    branch_length,
    resolved_indels: resolve_indels(&edge_obs.indels, parent, node, alphabet),
  };
  Ok(SparseEdgeForwardOut { messages, subs_ml })
}

type SparseForwardOutput = Arc<(SparseNodeState, PerEdge<SparseEdgeForwardOut>)>;

struct SparseEdgeForwardOut {
  messages: SparseEdgeForward,
  subs_ml: Vec<Sub>,
}

// Every explicit site on either side and every change of reference needs
// one division and one product. Use the child label for both operations.
fn edge_sites(
  changes: &[Change],
  parent: &SparseSeqDistribution,
  backward: &SparseEdgeBackward,
  missing: &[(usize, usize)],
) -> CandidateSites {
  let child = &backward.msg_from_child;
  let mut events =
    CandidateSiteEvents::with_capacity(2, 2 * changes.len() + parent.variable.len() + child.variable.len());
  for &(pos, from, to) in changes {
    if range_contains(&backward.origins, pos) || range_contains(missing, pos) {
      continue;
    }
    events.insert(pos, SiteSlot::State, to);
    events.insert(pos, SiteSlot::Reference(0), from);
  }
  for (&pos, profile) in &parent.variable {
    if !range_contains(missing, pos) && !range_contains(&backward.origins, pos) {
      events.or_insert(pos, SiteSlot::State, profile.state);
    }
  }
  for (&pos, profile) in &child.variable {
    events.or_insert(pos, SiteSlot::State, profile.state);
  }
  events.finish()
}

fn compute_msg_to_child(
  pass: &SparsePasses<'_>,
  sites: &CandidateSites,
  key: GraphNodeKey,
  parent: &SparseSeqDistribution,
  backward: &SparseEdgeBackward,
) -> Result<SparseSeqDistribution, Report> {
  let alphabet = &pass.partition.alphabet;
  let counts = &pass.counts;
  let pi = pass.gtr.pi();
  let composition = counts.observed(key);
  let child_dis = &backward.msg_from_child;
  let mut seq_dis = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(sites.len()),
    fixed: FixedProfiles::default(),
    log_lh: forward_log_lh_remove_child(parent.log_lh, backward.msg_from_child.log_lh),
    partial: PartialGroups::default(),
  };
  let mut delta_ll = LogLh::ZERO;
  let mut removed = AsciiTable::<usize>::default();
  for (pos, child_state, references) in sites.iter() {
    if range_contains(&backward.origins, pos) {
      seq_dis
        .variable
        .insert_with(pos, child_state, pi.len(), |row| aview_mut1(row).assign(pi));
      removed[child_state] += 1;
      continue;
    }
    let parent_state = references[0].unwrap_or(child_state);
    let divisor = child_dis.profile_at(pos, child_state).ok_or_else(|| {
      make_internal_report!("Position {pos} has no profile of state {child_state} in the child message")
    })?;
    let numerator = parent
      .profile_at(pos, parent_state)
      .ok_or_else(|| make_internal_report!("Position {pos} has no posterior of state {parent_state}"))?;
    let mut dis = divide_out_site(numerator, divisor);
    let normalization = normalize_1d_inplace(aview_mut1(&mut dis), 1.0);
    delta_ll = forward_log_lh_add_normalization(delta_ll, normalization);
    seq_dis.variable.insert(pos, child_state, &dis);
    removed[child_state] += 1;
  }
  let mut partial = Vec::new();
  let messages = [parent, child_dis];
  let missing = [backward.origins.as_slice(), &[][..]];
  let specs = group_specs(&messages, &missing, counts.missing(key));
  for group in counts.groups(key, specs, |start, end| sites.in_range(start, end)) {
    let (spec, counts) = group?;
    let start = spec.ranges[0].0;
    let origin = range_contains(&backward.origins, start);
    let posterior = parent.fixed_profiles_at(start);
    let child_fixed = child_dis.fixed_profiles_at(start);
    let mut fixed = FixedProfiles::default();
    for (state, &count) in alphabet.canonical().zip(&counts) {
      removed[state] += count;
      if origin {
        fixed.insert(state, count, pi.iter().copied().collect());
        continue;
      }
      let (Some(numerator), Some(divisor)) = (posterior.get(state), child_fixed.get(state)) else {
        return Err(make_internal_report!(
          "Position {start} has no shared profile of state {state} in the posterior or in the child message"
        ));
      };
      let mut dis = divide_out_site(&numerator.dis, &divisor.dis);
      let normalization = normalize_1d_inplace(aview_mut1(&mut dis), count.to_f64_exact());
      delta_ll = forward_log_lh_add_normalization(delta_ll, normalization);
      fixed.insert(state, count, dis);
    }
    partial.push(PartialGroup {
      ranges: spec.ranges.into(),
      fixed,
    });
  }
  seq_dis.partial = partial.into_iter().collect();
  for fixed in parent.fixed.iter() {
    let state = fixed.state;
    let mut dis = divide_out_site(&fixed.dis, &child_dis.fixed[state].dis);
    let count = composition
      .get(state)
      .ok_or_else(|| make_internal_report!("Fixed state {state} has no count"))?
      .checked_sub(removed[state])
      .ok_or_else(|| make_internal_report!("Removed sites exceed child composition for {state}"))?;
    let normalization = normalize_1d_inplace(aview_mut1(&mut dis), count.to_f64_exact());
    delta_ll = forward_log_lh_add_normalization(delta_ll, normalization);
    seq_dis.fixed.insert(state, count, dis);
  }
  seq_dis.log_lh += delta_ll;
  Ok(seq_dis)
}

fn resolve_indels(
  indels: &[InDel],
  parent: &SparseNodeState,
  child: &SparseNodeState,
  alphabet: &Alphabet,
) -> Option<Box<[InDel]>> {
  let mut corrected = None;
  for (index, indel) in indels.iter().enumerate() {
    let node = if indel.is_deletion() { parent } else { child };
    let (start, end) = indel.range;
    let first = node.map_changes.partition_point(|s| s.pos() < start);
    let changes = node.map_changes[first..]
      .iter()
      .take_while(|s| s.pos() < end)
      .map(Sub::pos);
    for pos in node
      .profile
      .variable
      .in_range(start, end)
      .map(|(pos, _)| pos)
      .chain(changes)
    {
      let original = indel.seq[pos - start];
      let resolved = node.map_state(pos, original, alphabet);
      if resolved != original {
        corrected.get_or_insert_with(|| Box::<[InDel]>::from(indels))[index].seq[pos - start] = resolved;
      }
    }
  }
  corrected
}

fn compute_ml_subs_for_nodes(
  alphabet: &Alphabet,
  changes: &[Change],
  parent: &SparseNodeState,
  parent_obs: &SparseNodeObs,
  child: &SparseNodeState,
  child_obs: &SparseNodeObs,
) -> Result<Vec<Sub>, Report> {
  let positions = changes
    .iter()
    .map(|change| change.0)
    .chain(parent.profile.variable.keys().copied())
    .chain(child.profile.variable.keys().copied())
    .chain(parent.map_changes.iter().chain(&child.map_changes).map(Sub::pos))
    .sorted()
    .dedup();
  positions
    .filter_map(|pos| {
      if range_contains(&parent_obs.ranges.non_char, pos) || range_contains(&child_obs.ranges.non_char, pos) {
        return None;
      }
      let label = |node: &SparseNodeState| {
        node
          .profile
          .variable
          .get(pos)
          .map(|var| var.state)
          .or_else(|| node.fixed_change(pos).map(Sub::reff))
      };
      let (from, to) = if let Ok(i) = changes.binary_search_by_key(&pos, |change| change.0) {
        (changes[i].1, changes[i].2)
      } else {
        let state = label(parent).or_else(|| label(child))?;
        (state, state)
      };
      let parent_state = parent.map_state(pos, from, alphabet);
      let child_state = child.map_state(pos, to, alphabet);
      (parent_state != child_state && alphabet.is_canonical(parent_state) && alphabet.is_canonical(child_state))
        .then(|| Sub::new(parent_state, pos, child_state))
    })
    .collect()
}
