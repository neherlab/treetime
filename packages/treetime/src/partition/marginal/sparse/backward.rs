use super::counts::Counts;
use super::layout::{Layout, group_specs};
use crate::alphabet::alphabet::Alphabet;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::update::MarginalBackward;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
use crate::partition::marginal::sparse::message::{combine_messages, propagate_raw};
use crate::partition::marginal::sparse::partition::SparsePasses;
use crate::partition::storage::sparse::{
  FixedProfiles, PartialGroups, SparseEdgeBackward, SparseEdgeObs, SparseNodeObs, SparseNodeState,
  SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::{aview_mut1, aview1};
use smallvec::smallvec;
use std::iter;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule_scan::{NodeEdgeMaps, PerEdge};
use treetime_primitives::LogLh;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::make_internal_report;

pub(super) fn run(pass: &SparsePasses<'_>) -> Result<MarginalBackward<SparseNodeState, SparseEdgeBackward>, Report> {
  let schedule = &pass.schedule;
  let inheritance = &pass.partition.inheritance;
  let nodes = pass.partition.obs_nodes.iter().collect();
  let edges = pass.partition.obs_edges.iter().collect();
  let outputs = schedule.scan_up(
    inheritance.join_parent_edge(schedule, nodes, edges),
    |key, (obs, edge_obs), children| match obs {
      Some(obs) => backward_node(pass, key, obs, edge_obs, &children),
      None => Ok((None, None)),
    },
  )?;
  let NodeEdgeMaps { nodes, edges } = inheritance.split_parent_edge(schedule, outputs.unwrap_present().into_map()?)?;
  Ok(MarginalBackward {
    node_states: nodes,
    backward: edges,
  })
}

fn backward_node(
  pass: &SparsePasses<'_>,
  key: GraphNodeKey,
  obs: &SparseNodeObs,
  edge_obs: Option<&SparseEdgeObs>,
  children: &[SparseBackwardOutput],
) -> Result<(SparseBackwardOutput, SparseBackwardOutput), Report> {
  pass.cancel.check()?;
  let partition = pass.partition;
  let gtr = pass.gtr;

  let inheritance = &partition.inheritance;
  let children = inheritance.child_messages(&pass.schedule, key, children)?;
  let no_data = pass.counts.missing(key);
  let msg_to_parent = if children.is_empty() {
    leaf_message(obs, &partition.alphabet, pass.counts.observed(key))?
  } else {
    let child_edges = child_edges(key, &children)?;
    combine_child_messages(pass, key, &children, &child_edges, no_data)?
  };

  let (profile, parent_message) = match (inheritance.parent(&pass.schedule, key), edge_obs) {
    (Some((_, parent, edge_key)), Some(_)) => {
      let branch_length = fix_branch_length(partition.total_length, pass.branch_lengths[&edge_key]);
      // Propagation also covers the origin rows, whose values no one reads: the
      // parent skips them and `origin_log_lh()` carries their scalar instead.
      // Their keys stay, because `edge_sites()` needs them to place the prior.
      let mut msg_from_child = propagate_raw(&gtr.expQt(branch_length).t().to_owned(), &msg_to_parent);
      let origins = range_difference(pass.counts.missing(parent), no_data);
      if !origins.is_empty() {
        msg_from_child.log_lh += origin_log_lh(pass, key, &origins, &msg_to_parent)?;
      }
      (
        SparseSeqDistribution::default(),
        smallvec![SparseEdgeBackward {
          msg_to_parent,
          msg_from_child,
          origins,
        }],
      )
    },
    (None, None) => {
      let profile = if children.is_empty() {
        singleton_root(pass, key, &msg_to_parent)?
      } else {
        msg_to_parent
      };
      (profile, PerEdge::new())
    },
    _ => {
      return Err(make_internal_report!(
        "Sparse marginal backward pass received an inconsistent parent edge at node {key}"
      ));
    },
  };

  let output = Arc::new((
    SparseNodeState {
      profile,
      map_changes: vec![],
    },
    parent_message,
  ));
  Ok((Some(Arc::clone(&output)), Some(output)))
}

/// Integrate the independent components here. The parent skips their rows
/// entirely, but retains this scalar along with the child's other log scales.
fn origin_log_lh(
  pass: &SparsePasses<'_>,
  key: GraphNodeKey,
  origins: &[(usize, usize)],
  subtree: &SparseSeqDistribution,
) -> Result<LogLh, Report> {
  let log_z = |row: &[f64]| aview1(row).dot(pass.gtr.pi()).ln();
  let mut total = 0.0;
  for &(start, end) in origins {
    for (_, site) in subtree.variable.profiles_in_range(start, end) {
      total += log_z(site.dis);
    }
  }
  // The absent parent splits the subtree layout at each insertion boundary.
  let empty = SparseSeqDistribution::default();
  let messages = [&empty, subtree];
  let missing = [origins, &[][..]];
  let specs = group_specs(&messages, &missing, &[]).filter(|spec| range_contains(origins, spec.ranges[0].0));
  for group in pass.counts.groups(key, specs, |start, end| {
    subtree
      .variable
      .profiles_in_range(start, end)
      .map(|(_, site)| site.state)
  }) {
    let (spec, counts) = group?;
    let profiles = subtree.fixed_profiles_at(spec.ranges[0].0);
    for (state, count) in pass.partition.alphabet.canonical().zip(counts) {
      if count > 0 {
        total += count.to_f64_exact() * log_z(&profiles[state].dis);
      }
    }
  }
  Ok(LogLh::new(total))
}

fn combine_child_messages(
  pass: &SparsePasses<'_>,
  key: GraphNodeKey,
  children: &[CarriedChild<'_>],
  child_edges: &[&SparseEdgeBackward],
  no_data: &[(usize, usize)],
) -> Result<SparseSeqDistribution, Report> {
  let partition = pass.partition;
  let alphabet = &partition.alphabet;
  let child_messages = child_edges.iter().map(|edge| &edge.msg_from_child).collect_vec();
  let missing = children
    .iter()
    .map(|&(child, _, _)| pass.counts.missing(child))
    .collect_vec();
  let n_events = izip!(children, &child_messages)
    .map(|(&(_, edge, _), message)| 2 * pass.states.subs(edge).len() + message.variable.len())
    .sum();
  let mut events = CandidateSiteEvents::with_capacity(children.len(), n_events);
  for (ci, (&(_, edge, _), message)) in izip!(children, &child_messages).enumerate() {
    for sub in pass.states.subs(edge) {
      let (pos, parent, child) = (sub.pos(), sub.reff(), sub.qry());
      if range_contains(no_data, pos) || range_contains(missing[ci], pos) {
        continue;
      }
      events.insert(pos, SiteSlot::State, parent);
      events.insert(pos, SiteSlot::Reference(ci), child);
    }
    for (&pos, profile) in &message.variable {
      if !range_contains(no_data, pos) {
        events.or_insert(pos, SiteSlot::State, profile.state);
      }
    }
  }
  let mut sites = events.finish();
  sites.fill_missing_references(|ci, pos, state| {
    if range_contains(missing[ci], pos) {
      alphabet.unknown()
    } else {
      state
    }
  });
  let specs = group_specs(&child_messages, &missing, no_data);
  let groups = pass.counts.groups(key, specs, |start, end| sites.in_range(start, end));
  let layout = Layout::new(alphabet, pass.counts.observed(key), &sites, groups)?;
  combine_messages(
    &child_messages,
    alphabet,
    partition
      .inheritance
      .parent(&pass.schedule, key)
      .is_none()
      .then_some(pass.gtr.pi()),
    layout,
  )
}

fn singleton_root(
  pass: &SparsePasses<'_>,
  key: GraphNodeKey,
  leaf: &SparseSeqDistribution,
) -> Result<SparseSeqDistribution, Report> {
  let mut events = CandidateSiteEvents::with_capacity(1, leaf.variable.len());
  for (pos, site) in &leaf.variable {
    events.insert(*pos, SiteSlot::State, site.state);
  }
  let sites = events.finish();
  let alphabet = &pass.partition.alphabet;
  let layout = Layout::new(alphabet, pass.counts.observed(key), &sites, iter::empty())?;
  combine_messages(&[leaf], alphabet, Some(pass.gtr.pi()), layout)
}

type SparseBackwardOutput = Option<Arc<(SparseNodeState, PerEdge<SparseEdgeBackward>)>>;

fn child_edges<'c>(key: GraphNodeKey, children: &[CarriedChild<'c>]) -> Result<Vec<&'c SparseEdgeBackward>, Report> {
  children
    .iter()
    .map(|&(child_key, _, child)| {
      child.1.first().ok_or_else(|| {
        make_internal_report!("Backward child {child_key} of node {key} published no message for its parent edge")
      })
    })
    .collect()
}

type CarriedChild<'c> = (
  GraphNodeKey,
  GraphEdgeKey,
  &'c Arc<(SparseNodeState, PerEdge<SparseEdgeBackward>)>,
);

pub(super) fn leaf_message(
  obs: &SparseNodeObs,
  alphabet: &Alphabet,
  covered: &Counts,
) -> Result<SparseSeqDistribution, Report> {
  let mut defaults = covered.clone();
  let mut variable = VarPosMap::with_capacity(obs.fitch.variable.len());
  for (pos, profile) in &obs.fitch.variable {
    let dis = alphabet.construct_profile(profile.chars())?;
    let chosen = obs
      .fitch
      .chosen_state
      .get(pos)
      .copied()
      .filter(|state| alphabet.is_canonical(*state));
    // Only resolved observations include the listed site in a canonical count.
    if let Some(state) = chosen {
      super::layout::exclude_site(alphabet, &mut defaults, *pos, state)?;
    }
    let state = chosen.unwrap_or_else(|| profile.get_one());
    variable.insert_with(*pos, state, dis.len(), |row| aview_mut1(row).assign(&dis));
  }
  let mut fixed = FixedProfiles::default();
  for (state, count) in alphabet.canonical().zip(defaults) {
    fixed.insert(state, count, alphabet.get_profile(state)?.iter().copied().collect());
  }
  Ok(SparseSeqDistribution {
    variable,
    fixed,
    log_lh: LogLh::ZERO,
    partial: PartialGroups::default(),
  })
}
