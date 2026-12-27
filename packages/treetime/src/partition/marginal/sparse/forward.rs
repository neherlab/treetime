use super::counts::Counts;
use super::layout::{Factor, GroupSpec, Layout, group_specs};
use crate::alphabet::alphabet::Alphabet;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::normalize::{forward_log_lh_add_normalization, forward_log_lh_remove_child};
use crate::partition::marginal::shared::update::MarginalForward;
use crate::partition::marginal::sparse::candidate_sites::{Candidate, CandidateSites};
use crate::partition::marginal::sparse::message::{
  combine_messages, divide_out_site, normalize_1d_inplace, propagate_inherited,
};
use crate::partition::marginal::sparse::partition::SparsePasses;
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
use treetime_primitives::LogLh;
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
        &pass.states.node(key),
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

  let own = pass.states.node(key);
  let changes = pass.states.subs(edge_key);
  let sites = edge_sites(changes, &parent.profile, backward, &obs.ranges.non_char);
  let Division { msg_to_child, groups } = compute_msg_to_child(pass, &sites, key, &parent.profile, backward)?;

  let branch_length = fix_branch_length(partition.total_length, pass.branch_lengths[&edge_key]);
  let transition = gtr.expQt(branch_length);
  let msg_from_parent = propagate_inherited(&transition, &msg_to_child, &backward.origins);
  let messages = [&msg_from_parent, &backward.msg_to_parent];
  let layout = Layout::from_division(
    alphabet,
    &msg_from_parent,
    #[cfg(debug_assertions)]
    pass.counts.observed(key),
    &sites,
    groups.into_iter().map(Ok),
  );
  let profile = combine_messages(&messages, alphabet, None, layout)?;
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
  changes: &[Sub],
  parent: &SparseSeqDistribution,
  backward: &SparseEdgeBackward,
  missing: &[(usize, usize)],
) -> CandidateSites {
  let inherited = |pos| !range_contains(missing, pos) && !range_contains(&backward.origins, pos);
  let substitutions = changes
    .iter()
    .filter(|sub| inherited(sub.pos()))
    .map(|sub| Candidate::substitution(sub.pos(), sub.qry(), 0, sub.reff()));
  let above = parent
    .variable
    .iter()
    .filter(|(pos, _)| inherited(**pos))
    .map(|(&pos, profile)| Candidate::explicit(pos, profile.state, 0));
  let below = backward
    .msg_to_parent
    .variable
    .iter()
    .map(|(&pos, profile)| Candidate::explicit(pos, profile.state, 1));
  let before = |a: &Candidate, b: &Candidate| a.pos <= b.pos;
  CandidateSites::from_sorted(2, substitutions.merge_by(above, before).merge_by(below, before))
}

// Only the outgoing message survives this edge. The product uses the
// same partition, with the parent factor replaced by the divided row.
struct Division {
  msg_to_child: SparseSeqDistribution,
  groups: Vec<(GroupSpec, Counts)>,
}

fn compute_msg_to_child(
  pass: &SparsePasses<'_>,
  sites: &CandidateSites,
  key: GraphNodeKey,
  parent: &SparseSeqDistribution,
  backward: &SparseEdgeBackward,
) -> Result<Division, Report> {
  let alphabet = &pass.partition.alphabet;
  let counts = &pass.counts;
  let pi = pass.gtr.pi();
  let child_dis = &backward.msg_from_child;
  let mut seq_dis = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(sites.len()),
    fixed: FixedProfiles::default(),
    log_lh: forward_log_lh_remove_child(parent.log_lh, backward.msg_from_child.log_lh),
    partial: PartialGroups::default(),
  };
  let mut delta_ll = LogLh::ZERO;
  let messages = [parent, child_dis];
  let missing = [backward.origins.as_slice(), &[][..]];
  let specs = group_specs(&messages, &missing, counts.missing(key));
  let groups = counts.groups(key, specs, |start, end| sites.in_range(start, end));
  let layout = Layout::new(alphabet, counts.observed(key), sites, groups)?;
  for (pos, child_state, references) in sites.iter() {
    if range_contains(&backward.origins, pos) {
      seq_dis
        .variable
        .insert_with(pos, child_state, pi.len(), |row| aview_mut1(row).assign(pi));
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
  }
  let mut partial = Vec::new();
  let mut groups = Vec::new();
  let defaults = layout.visit_groups(|mut spec, counts| {
    let start = spec.ranges[0].0;
    let mut factors = [Factor::Default; 2];
    for &(index, factor) in &spec.factors {
      factors[index] = factor;
    }
    let [above, below] = factors;
    let origin = above == Factor::Missing;
    let posterior = match above {
      Factor::Group(i) => &parent.partial[i].fixed,
      _ => &parent.fixed,
    };
    let child_fixed = match below {
      Factor::Group(i) => &child_dis.partial[i].fixed,
      _ => &child_dis.fixed,
    };
    let mut fixed = FixedProfiles::default();
    for (state, &count) in alphabet.canonical().zip(&counts) {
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
    // Replace only the parent factor, preserving the subtree table and origin boundaries.
    let row = (0, Factor::Group(partial.len()));
    if above == Factor::Default {
      spec.factors.insert(0, row);
    } else {
      debug_assert_eq!(spec.factors[0].0, 0);
      spec.factors[0] = row;
    }
    spec.force_keep = origin || below != Factor::Default;
    partial.push(PartialGroup {
      ranges: Arc::clone(&spec.ranges),
      fixed,
    });
    groups.push((spec, counts));
    Ok(())
  })?;
  seq_dis.partial = partial.into_iter().collect();
  for (state, count) in alphabet.canonical().zip(defaults) {
    let mut dis = divide_out_site(&parent.fixed[state].dis, &child_dis.fixed[state].dis);
    let normalization = normalize_1d_inplace(aview_mut1(&mut dis), count.to_f64_exact());
    delta_ll = forward_log_lh_add_normalization(delta_ll, normalization);
    seq_dis.fixed.insert(state, count, dis);
  }
  seq_dis.log_lh += delta_ll;
  Ok(Division {
    msg_to_child: seq_dis,
    groups,
  })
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
  changes: &[Sub],
  parent: &SparseNodeState,
  parent_obs: &SparseNodeObs,
  child: &SparseNodeState,
  child_obs: &SparseNodeObs,
) -> Result<Vec<Sub>, Report> {
  let positions = changes
    .iter()
    .map(Sub::pos)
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
      let (from, to) = if let Ok(i) = changes.binary_search_by_key(&pos, Sub::pos) {
        (changes[i].reff(), changes[i].qry())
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
