use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::normalize::{forward_log_lh_add_normalization, forward_log_lh_remove_child};
use crate::partition::marginal::shared::update::MarginalForward;
use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
use crate::partition::marginal::sparse::message::{
  combine_messages, divide_out_site, group_specs, normalize_1d_inplace, propagate_raw,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates};
use crate::partition::marginal::sparse::reconstruct::fixed_map_changes;
use crate::partition::storage::sparse::{
  FixedProfiles, Outside, PartialGroup, PartialGroups, SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs,
  SparseNodeObs, SparseNodeState, SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::aview_mut1;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::schedule_scan::{NodeEdgeMaps, PerEdge};
use treetime_primitives::{AsciiTable, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::make_internal_report;

pub(crate) fn process_forward_indexed(
  partition: &PartitionMarginalSparse,
  gtr: &GTR,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  node_states: NodeMap<SparseNodeState>,
  backward: &EdgeMap<SparseEdgeBackward>,
  cancel: &dyn Cancel,
) -> Result<MarginalForward<SparseNodeState, SparseEdgeForward, Vec<Sub>>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = &partition.inheritance;
  inheritance.require_one_parent(&schedule)?;
  let states = PathStates::new(partition, &schedule)?;
  let pass = SparseForwardPass {
    schedule: &schedule,
    states: &states,
    partition,
    gtr,
    branch_lengths,
    cancel,
  };
  let outputs = schedule.scan_down(
    inheritance.join_parent_edge(&schedule, node_states, backward.iter().collect()),
    |key, (node, backward), parents: PerEdge<Option<SparseForwardOutput>>| {
      let Some(node) = node else {
        return Ok((None, None));
      };
      let parent = inheritance.parent_message(&schedule, key, &parents)?;
      let (output, message) = pass.node(
        key,
        node,
        backward,
        parent.map(|(parent_key, edge_key, parent)| (parent_key, edge_key, &parent.0)),
      )?;
      Ok((Some(output), Some(message)))
    },
  )?;
  let NodeEdgeMaps { nodes, edges } = inheritance.split_parent_edge(&schedule, outputs.unwrap_present().into_map()?)?;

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

struct SparseForwardPass<'a> {
  schedule: &'a GraphSchedule<'a>,
  states: &'a PathStates<'a>,
  partition: &'a PartitionMarginalSparse,
  gtr: &'a GTR,
  branch_lengths: &'a EdgeMap<f64>,
  cancel: &'a dyn Cancel,
}

impl SparseForwardPass<'_> {
  fn node(
    &self,
    key: GraphNodeKey,
    mut node: SparseNodeState,
    backward: Option<&SparseEdgeBackward>,
    parent: Option<(GraphNodeKey, GraphEdgeKey, &SparseNodeState)>,
  ) -> Result<(SparseForwardOutput, SparseForwardOutput), Report> {
    self.cancel.check()?;
    let partition = self.partition;
    let edge = match (backward, parent) {
      (Some(backward), Some((parent_key, edge_key, parent))) => {
        Some(self.edge(key, parent_key, edge_key, &mut node, backward, parent)?)
      },
      (None, None) => {
        node.map_changes = fixed_map_changes(&node, &self.states.node(key), partition)?;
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
    &self,
    key: GraphNodeKey,
    parent_key: GraphNodeKey,
    edge_key: GraphEdgeKey,
    node: &mut SparseNodeState,
    backward: &SparseEdgeBackward,
    parent: &SparseNodeState,
  ) -> Result<SparseEdgeForwardOut, Report> {
    let partition = self.partition;
    let gtr = self.gtr;
    let alphabet = &partition.alphabet;
    let obs = &partition.obs_nodes[&key];
    let is_leaf = partition.inheritance.children(self.schedule, key).next().is_none();
    let edge_obs = &partition.obs_edges[&edge_key];
    let parent_obs = &partition.obs_nodes[&parent_key];

    let side = EdgeSide {
      states: self.states,
      edge: edge_key,
      child_obs: obs,
    };
    let OutsideMessage {
      msg_to_child,
      child_missing,
      child_outside,
    } = compute_msg_to_child(
      alphabet,
      &side,
      (parent, &self.states.node(parent_key)),
      parent_obs,
      edge_obs,
      backward,
      !is_leaf,
    )?;

    let n_events =
      3 * edge_obs.fitch_subs().len() + 2 * (msg_to_child.variable.len() + backward.msg_to_parent.variable.len());
    let mut events = CandidateSiteEvents::with_capacity(2, n_events);
    for mutation in edge_obs.fitch_subs() {
      let current_state = mutation.qry();
      events.insert(mutation.pos(), SiteSlot::State, current_state);
      events.or_insert(mutation.pos(), SiteSlot::Reference(0), mutation.reff());
      events.or_insert(mutation.pos(), SiteSlot::Reference(1), current_state);
    }
    for (pos, profile) in &msg_to_child.variable {
      if !range_contains(&backward.child_no_data, *pos) {
        let state = if range_contains(&parent_obs.non_char, *pos) {
          profile.state
        } else {
          self.states.child_state(edge_key, *pos, profile.state)
        };
        events.or_insert(*pos, SiteSlot::State, state);
        events.or_insert(*pos, SiteSlot::Reference(0), profile.state);
      }
    }
    for (pos, profile) in &backward.msg_to_parent.variable {
      events.or_insert(*pos, SiteSlot::State, profile.state);
      events.or_insert(*pos, SiteSlot::Reference(1), profile.state);
    }
    let mut sites = events.finish();
    sites.relabel(|pos, state| own_state(alphabet, obs, pos, state));
    let own = self.states.node(key);

    let branch_length = fix_branch_length(partition.total_length, self.branch_lengths[&edge_key]);
    let msg_from_parent = propagate_forward(gtr, branch_length, &msg_to_child);
    let messages = [&msg_from_parent, &backward.msg_to_parent];
    let specs = group_specs(&messages, &[&[], &[]], Some(1), &[]);
    let profile = combine_messages(&obs.composition, &messages, &sites, alphabet, None, &own, specs)?;
    node.profile = profile;
    node.outside = if child_missing.is_empty() && child_outside.is_empty() {
      Outside::default()
    } else {
      let carried = propagate_forward(
        gtr,
        branch_length,
        &SparseSeqDistribution {
          variable: child_missing,
          partial: child_outside,
          ..SparseSeqDistribution::default()
        },
      );
      Outside {
        variable: carried.variable,
        groups: carried.partial,
      }
    };

    node.map_changes = fixed_map_changes(node, &own, partition)?;
    let subs_ml = compute_ml_subs_for_nodes(alphabet, &side, parent, parent_obs, node, edge_obs, backward)?;

    let messages = SparseEdgeForward {
      msg_to_child,
      branch_length,
      resolved_indels: resolve_indels(&edge_obs.indels, parent, node, alphabet),
    };
    Ok(SparseEdgeForwardOut { messages, subs_ml })
  }
}

type SparseForwardOutput = Arc<(SparseNodeState, PerEdge<SparseEdgeForwardOut>)>;

struct SparseEdgeForwardOut {
  messages: SparseEdgeForward,
  subs_ml: Vec<Sub>,
}

fn propagate_forward(gtr: &GTR, branch_length: f64, message: &SparseSeqDistribution) -> SparseSeqDistribution {
  propagate_raw(&gtr.expQt(branch_length), message)
}

struct EdgeSide<'s> {
  states: &'s PathStates<'s>,
  edge: GraphEdgeKey,
  child_obs: &'s SparseNodeObs,
}

impl EdgeSide<'_> {
  fn child_has_state(&self, pos: usize) -> bool {
    !range_contains(&self.child_obs.non_char, pos)
  }
}

fn compute_msg_to_child(
  alphabet: &Alphabet,
  side: &EdgeSide<'_>,
  (parent, parent_sequence): (&SparseNodeState, &dyn NodeSeq),
  parent_obs: &SparseNodeObs,
  edge_obs: &SparseEdgeObs,
  backward: &SparseEdgeBackward,
  outside_at_missing: bool,
) -> Result<OutsideMessage, Report> {
  let child_dis = &backward.msg_from_child;
  let n_events = 2 * (edge_obs.fitch_subs().len() + parent.profile.variable.len() + child_dis.variable.len());
  let mut events = CandidateSiteEvents::with_capacity(1, n_events);
  for mutation in edge_obs.fitch_subs() {
    events.insert(mutation.pos(), SiteSlot::Reference(0), mutation.qry());
    events.insert(mutation.pos(), SiteSlot::State, mutation.reff());
  }
  let parent_has_state = |pos: usize| !range_contains(&parent_obs.non_char, pos);
  for (pos, profile) in &parent.profile.variable {
    if !range_contains(&backward.child_no_data, *pos) {
      events.or_insert(*pos, SiteSlot::Reference(0), profile.state);
      events.or_insert(*pos, SiteSlot::State, profile.state);
    }
  }
  for (pos, profile) in &child_dis.variable {
    if !range_contains(&backward.child_no_data, *pos) {
      events.or_insert(*pos, SiteSlot::Reference(0), profile.state);
      let state = if parent_has_state(*pos) {
        side.states.parent_state(side.edge, *pos, profile.state)
      } else {
        profile.state
      };
      events.or_insert(*pos, SiteSlot::State, state);
    }
  }
  let sites = events.finish();

  let mut seq_dis = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(sites.len()),
    fixed: FixedProfiles::default(),
    log_lh: forward_log_lh_remove_child(parent.profile.log_lh, backward.msg_from_child.log_lh),
    partial: PartialGroups::default(),
  };
  let mut delta_ll = LogLh::ZERO;
  let mut removed = AsciiTable::<usize>::default();
  for (pos, parent_state, child_state) in sites.iter() {
    let reference = child_state[0].ok_or_else(|| make_internal_report!("Position {pos} has no child state"))?;
    let child_state = if side.child_has_state(pos) {
      side.states.child_state(side.edge, pos, parent_state)
    } else {
      reference
    };
    let divisor = child_dis.profile_at(pos, child_state).ok_or_else(|| {
      make_internal_report!("Position {pos} has no profile of state {child_state} in the child message")
    })?;
    let numerator = parent
      .profile
      .profile_at(pos, parent_state)
      .ok_or_else(|| make_internal_report!("Position {pos} has no posterior of state {parent_state}"))?;
    let mut dis = divide_out_site(numerator, divisor);
    let normalization = normalize_1d_inplace(aview_mut1(&mut dis), 1.0);
    delta_ll = forward_log_lh_add_normalization(delta_ll, normalization);
    if parent_has_state(pos) {
      seq_dis.variable.insert(pos, parent_state, &dis);
      removed[parent_state] += 1;
    } else {
      seq_dis.variable.insert(pos, child_state, &dis);
    }
  }
  let mut child_missing = VarPosMap::default();
  let missing_in_child = &backward.child_no_data;
  let listed = sites.iter().map(|(pos, _, _)| pos).collect_vec();
  let counts = parent_sequence.count_states(alphabet, missing_in_child, &listed);
  for (state, count) in alphabet.canonical().zip(counts) {
    removed[state] += count;
  }
  let child_outside = if outside_at_missing {
    child_missing = outside_variables(parent, missing_in_child, |pos| sites.contains(pos));
    outside_groups(parent, missing_in_child, listed.iter().copied())
  } else {
    PartialGroups::default()
  };
  let mut partial = Vec::new();
  // A posterior group can span different child factors, including missing
  // intervals. Divide only after refining both layouts and excluding no-data sites.
  let messages = [&parent.profile, child_dis];
  for spec in group_specs(&messages, &[&[], &[]], None, missing_in_child) {
    let start = spec.ranges[0].0;
    let counts = parent_sequence.count_states(alphabet, &spec.ranges, &listed);
    let child_fixed = child_dis.fixed_profiles_at(start);
    let Some(index) = parent.profile.group_at(start) else {
      // A child group folded into the default posterior still affects normalization.
      for (state, &count) in alphabet.canonical().zip(&counts) {
        let (Some(posterior), Some(partial), Some(default)) = (
          parent.profile.fixed.get(state),
          child_fixed.get(state),
          child_dis.fixed.get(state),
        ) else {
          continue;
        };
        let ratio: f64 = izip!(&posterior.dis, &partial.dis, &default.dis)
          .map(|(&p, &g, &d)| if d > 0.0 { p * g / d } else { 0.0 })
          .sum();
        if count > 0 && ratio > 0.0 {
          delta_ll += LogLh::new(-count.to_f64_exact() * ratio.ln());
        }
      }
      continue;
    };
    let group = &parent.profile.partial[index];
    let mut fixed = FixedProfiles::default();
    for (state, &count) in alphabet.canonical().zip(&counts) {
      let (Some(numerator), Some(divisor)) = (group.fixed.get(state), child_fixed.get(state)) else {
        continue;
      };
      removed[state] += count;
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
  for fixed in parent.profile.fixed.iter() {
    let state = fixed.state;
    let mut dis = divide_out_site(&fixed.dis, &child_dis.fixed[state].dis);
    let count = parent_obs
      .composition
      .get(state)
      .ok_or_else(|| make_internal_report!("Fixed state {state} has no count"))?
      .checked_sub(removed[state])
      .ok_or_else(|| make_internal_report!("Removed sites exceed parent composition for {state}"))?;
    let normalization = normalize_1d_inplace(aview_mut1(&mut dis), count.to_f64_exact());
    delta_ll = forward_log_lh_add_normalization(delta_ll, normalization);
    seq_dis.fixed.insert(state, count, dis);
  }
  seq_dis.log_lh += delta_ll;
  Ok(OutsideMessage {
    msg_to_child: seq_dis,
    child_missing,
    child_outside,
  })
}

struct OutsideMessage {
  msg_to_child: SparseSeqDistribution,
  child_missing: VarPosMap,
  child_outside: PartialGroups,
}

pub(crate) fn outside_variables(
  parent: &SparseNodeState,
  ranges: &[(usize, usize)],
  listed: impl Fn(usize) -> bool,
) -> VarPosMap {
  let mut fill = VarPosMap::default();
  for &(start, end) in ranges {
    for posteriors in [&parent.profile.variable, &parent.outside.variable] {
      for (pos, _) in posteriors.in_range(start, end) {
        if !listed(pos)
          && !fill.contains_key(pos)
          && let Some(posterior) = posteriors.get(pos)
        {
          fill.insert(pos, posterior.state, posterior.dis);
        }
      }
    }
  }
  fill
}

pub(crate) fn outside_groups(
  parent: &SparseNodeState,
  ranges: &[(usize, usize)],
  listed: impl Iterator<Item = usize>,
) -> PartialGroups {
  let points = listed
    .chain(parent.profile.variable.keys().copied())
    .chain(parent.outside.variable.keys().copied())
    .sorted_unstable()
    .dedup()
    .map(|pos| (pos, pos + 1))
    .collect_vec();
  let mut remaining = range_difference(ranges, &points);
  let mut groups = Vec::new();
  for group in parent.outside.groups.iter().chain(parent.profile.partial.iter()) {
    if remaining.is_empty() {
      break;
    }
    let held = range_intersection(&[remaining.clone(), group.ranges.to_vec()]);
    if !held.is_empty() {
      remaining = range_difference(&remaining, &held);
      groups.push(PartialGroup {
        ranges: held.into(),
        fixed: group.fixed.clone(),
      });
    }
  }
  if !remaining.is_empty() {
    groups.push(PartialGroup {
      ranges: remaining.into(),
      fixed: parent.profile.fixed.clone(),
    });
  }
  groups.into_iter().collect()
}

// Insertions carry the child's resolved letters, deletions the parent's.
// Sparse corrections leave the original parsimony events available for inference.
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
  side: &EdgeSide<'_>,
  parent: &SparseNodeState,
  parent_obs: &SparseNodeObs,
  child: &SparseNodeState,
  edge_obs: &SparseEdgeObs,
  backward: &SparseEdgeBackward,
) -> Result<Vec<Sub>, Report> {
  let child_obs = side.child_obs;
  let positions = edge_obs
    .fitch_subs()
    .iter()
    .map(Sub::pos)
    .chain(parent.profile.variable.keys().copied())
    .chain(child.profile.variable.keys().copied())
    .chain(parent.map_changes.iter().chain(&child.map_changes).map(Sub::pos))
    .sorted()
    .dedup();
  positions
    .filter_map(|pos| {
      if range_contains(&parent_obs.non_char, pos)
        || range_contains(&child_obs.non_char, pos)
        || range_contains(&backward.child_no_data, pos)
      {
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
      let reference = label(parent).unwrap_or_else(|| {
        side
          .states
          .parent_state(side.edge, pos, label(child).unwrap_or_else(|| alphabet.unknown()))
      });
      let parent_state = parent.map_state(pos, reference, alphabet);
      let child_state = child.map_state(pos, side.states.child_state(side.edge, pos, reference), alphabet);
      (parent_state != child_state && alphabet.is_canonical(parent_state) && alphabet.is_canonical(child_state))
        .then(|| Sub::new(parent_state, pos, child_state))
    })
    .collect()
}
