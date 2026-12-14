use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::normalize::{forward_log_lh_add_normalization, forward_log_lh_remove_child};
use crate::partition::marginal::shared::update::MarginalForward;
use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
use crate::partition::marginal::sparse::message::{
  GroupInputs, combine_messages, divide_out_site, group_specs, normalize_1d_inplace, propagate_raw,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates};
use crate::partition::marginal::sparse::reconstruct::map_state;
use crate::partition::storage::sparse::{
  FixedProfiles, PartialGroup, PartialGroups, SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseNodeObs,
  SparseNodeState, SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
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
use treetime_utils::interval::range_intersection::{range_intersection, range_intersection_iter};
use treetime_utils::interval::range_union::range_union;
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
  let states = PathStates::new(partition, &schedule, &node_states)?;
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
    forward.insert(
      edge_key,
      SparseEdgeForward {
        msg_to_child: out.msg_to_child,
        msg_from_parent: out.msg_from_parent,
      },
    );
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
      (None, None) => None,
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
      partition.impute_missing_data || !is_leaf,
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
        // The label is the parent's Fitch state where the parent has a character, and the child's otherwise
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
    let specs = group_specs(&messages, &[&[], &[]], &[false, true], &[]);
    let profile = combine_messages(
      &obs.composition,
      &messages,
      &sites,
      alphabet,
      None,
      Some(GroupInputs {
        sequence: &own,
        specs: &specs,
      }),
    )?;
    node.profile = profile;
    let mut msg_from_parent = if is_leaf {
      msg_from_parent
    } else {
      node.globally_missing = Arc::clone(&parent.globally_missing);
      SparseSeqDistribution::default()
    };
    if !child_missing.is_empty() || !child_outside.is_empty() {
      let carried = propagate_forward(
        gtr,
        branch_length,
        &SparseSeqDistribution {
          variable: child_missing,
          partial: child_outside,
          ..SparseSeqDistribution::default()
        },
      );
      let listed = if is_leaf {
        &mut msg_from_parent.variable
      } else {
        &mut node.profile.variable
      };
      listed.merge(carried.variable);
      node.outside = carried.partial;
    }

    let subs_ml = compute_ml_subs_for_nodes(alphabet, &side, parent, parent_obs, node, edge_obs, backward)?;

    Ok(SparseEdgeForwardOut {
      msg_to_child,
      msg_from_parent,
      subs_ml,
    })
  }
}

type SparseForwardOutput = Arc<(SparseNodeState, PerEdge<SparseEdgeForwardOut>)>;

struct SparseEdgeForwardOut {
  msg_to_child: SparseSeqDistribution,
  msg_from_parent: SparseSeqDistribution,
  subs_ml: Vec<Sub>,
}

fn propagate_forward(gtr: &GTR, branch_length: f64, message: &SparseSeqDistribution) -> SparseSeqDistribution {
  propagate_raw(&gtr.expQt(branch_length), message)
}

/// The edge of a child, with which its states follow from its parent's
struct EdgeSide<'s> {
  states: &'s PathStates<'s>,
  edge: GraphEdgeKey,
  child_obs: &'s SparseNodeObs,
}

impl EdgeSide<'_> {
  /// Whether the child has a character, and so a Fitch state, at `pos`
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
  let globally_missing = parent.globally_missing.ranges();
  let missing_everywhere =
    range_intersection_iter([&backward.child_no_data, globally_missing].into_iter()).collect_vec();
  parent_sequence.for_each_state(&missing_everywhere, &mut |pos, parent_state| {
    if !sites.contains(pos) && alphabet.is_canonical(parent_state) {
      removed[parent_state] += 1;
    }
  });
  // Where the child's subtree has no data, the child takes the parent's posterior: one by one at the sites the parent
  // lists and those an indel of the edge covers, where the child's Fitch state no longer selects the parent's profile,
  // and at every other site through the profile of the parent's group that its inherited Fitch state selects
  let mut child_missing = VarPosMap::default();
  let missing_in_child = range_difference(&backward.child_no_data, globally_missing);
  parent_sequence.for_each_state(&missing_in_child, &mut |pos, parent_state| {
    if sites.contains(pos) {
      return;
    }
    if alphabet.is_canonical(parent_state) {
      removed[parent_state] += 1;
    }
    if outside_at_missing && let Some(posterior) = parent.profile.variable.get(pos) {
      child_missing.insert(pos, posterior.state, posterior.dis);
    }
  });
  let child_outside = if outside_at_missing {
    let indel_ranges = edge_obs.indels.iter().map(|indel| indel.range).collect_vec();
    let under_indels = range_intersection(&[missing_in_child.clone(), range_union(&[indel_ranges])]);
    for pos in under_indels.iter().flat_map(|&(start, end)| start..end) {
      if sites.contains(pos) || parent.profile.variable.contains_key(pos) {
        continue;
      }
      let state = side.states.parent_state(side.edge, pos, alphabet.gap());
      let posterior = parent.outside_at(pos, state).or_else(|| {
        alphabet
          .is_canonical(state)
          .then(|| parent.profile.profile_at(pos, state))
          .flatten()
      });
      if let Some(posterior) = posterior {
        child_missing.insert(pos, state, posterior);
      }
    }
    let listed = sites.iter().map(|(pos, _, _)| pos);
    outside_groups(parent, &range_difference(&missing_in_child, &under_indels), listed)
  } else {
    PartialGroups::default()
  };
  let listed = sites.iter().map(|(pos, _, _)| pos).collect_vec();
  for group in parent.profile.partial.iter() {
    // Sites where this child has no data are counted as removed above
    if group
      .ranges
      .first()
      .is_some_and(|&(start, _)| range_contains(&backward.child_no_data, start))
    {
      continue;
    }
    let counts = parent_sequence.count_states(alphabet, &group.ranges, &listed);
    // The groups of the parent are uniform in the factor of this child: divide out the one the parent took
    let child_fixed = group
      .ranges
      .first()
      .map_or(&child_dis.fixed, |&(start, _)| child_dis.fixed_profiles_at(start));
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
    seq_dis.partial.push(PartialGroup {
      ranges: group.ranges.clone(),
      fixed,
    });
  }
  // The backward pass folded the partial groups of this child that match the default profiles of the parent into
  // them, but counted them with their own profiles: restore the difference that dividing out the default child
  // profile loses
  let kept = parent
    .profile
    .partial
    .iter()
    .flat_map(|group| group.ranges.iter().copied())
    .sorted()
    .collect_vec();
  for group in child_dis.partial.iter() {
    let folded = range_difference(&group.ranges, &kept);
    let counts = parent_sequence.count_states(alphabet, &folded, &listed);
    for (state, &count) in alphabet.canonical().zip(&counts) {
      let (Some(posterior), Some(partial), Some(default)) = (
        parent.profile.fixed.get(state),
        group.fixed.get(state),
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
  }
  for fixed in parent.profile.fixed.iter() {
    let state = fixed.state;
    let mut dis = divide_out_site(&fixed.dis, &child_dis.fixed[state].dis);
    let count = parent_obs
      .composition
      .get(state)
      .ok_or_else(|| make_internal_report!("Fixed state {state} has no count"))?
      .saturating_sub(removed[state]);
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
  /// The parent's listed posteriors at the sites where the child's subtree has no data
  child_missing: VarPosMap,
  /// The parent's shared posteriors at the other such sites, by the parent's group that holds them
  child_outside: PartialGroups,
}

/// The parent's posteriors at the unlisted sites of `ranges`, without the sites `listed` and those the parent lists,
/// as groups that share the profiles of the parent's: its groups without data below, its partial groups, and its
/// default profiles
fn outside_groups(
  parent: &SparseNodeState,
  ranges: &[(usize, usize)],
  listed: impl Iterator<Item = usize>,
) -> PartialGroups {
  let points = listed
    .chain(parent.profile.variable.keys().copied())
    .sorted_unstable()
    .dedup()
    .map(|pos| (pos, pos + 1))
    .collect_vec();
  let mut remaining = range_difference(ranges, &points);
  let mut groups = PartialGroups::default();
  for group in parent.outside.iter().chain(parent.profile.partial.iter()) {
    if remaining.is_empty() {
      break;
    }
    let held = range_intersection(&[remaining.clone(), group.ranges.clone()]);
    if !held.is_empty() {
      remaining = range_difference(&remaining, &held);
      groups.push(PartialGroup {
        ranges: held,
        fixed: group.fixed.clone(),
      });
    }
  }
  if !remaining.is_empty() {
    groups.push(PartialGroup {
      ranges: remaining,
      fixed: parent.profile.fixed.clone(),
    });
  }
  groups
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
      // Where a node has no posterior, its Fitch state follows from the label of the other end or the edge's event
      let label = |node: &SparseNodeState| {
        node
          .profile
          .variable
          .get(pos)
          .map_or_else(|| alphabet.unknown(), |var| var.state)
      };
      let parent_state = map_state(parent, pos, alphabet, || {
        Some(side.states.parent_state(side.edge, pos, label(child)))
      });
      let child_state = map_state(child, pos, alphabet, || {
        Some(side.states.child_state(side.edge, pos, label(parent)))
      });
      (parent_state != child_state && alphabet.is_canonical(parent_state) && alphabet.is_canonical(child_state))
        .then(|| Sub::new(parent_state, pos, child_state))
    })
    .collect()
}
