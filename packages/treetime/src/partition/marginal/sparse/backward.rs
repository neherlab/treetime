use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::update::MarginalBackward;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
use crate::partition::marginal::sparse::message::{combine_messages, group_specs, propagate_raw};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::storage::sparse::{
  Outside, SharedProfiles, SharedTables, SparseEdgeBackward, SparseEdgeObs, SparseNodeObs, SparseNodeState,
  SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::aview_mut1;
use smallvec::smallvec;
use std::iter;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::schedule_scan::{NodeEdgeMaps, PerEdge};
use treetime_primitives::{AsciiChar, AsciiTable, LogLh};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection_iter;
use treetime_utils::interval::range_union::range_union;
use treetime_utils::make_internal_report;

pub(crate) fn process_backward_indexed(
  partition: &PartitionMarginalSparse,
  gtr: &GTR,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
) -> Result<MarginalBackward<SparseNodeState, SparseEdgeBackward>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = &partition.inheritance;
  inheritance.require_one_parent(&schedule)?;
  let states = PathStates::new(partition, &schedule)?;
  let nodes = partition.obs_nodes.iter().collect();
  let pass = SparseBackwardPass {
    schedule: &schedule,
    states: &states,
    partition,
    gtr,
    branch_lengths,
    cancel,
  };
  let edges = partition.obs_edges.iter().collect();
  let outputs = schedule.scan_up(
    inheritance.join_parent_edge(&schedule, nodes, edges),
    |key, (obs, edge_obs), children| match obs {
      Some(obs) => pass.node(key, obs, edge_obs, &children),
      None => Ok((None, None)),
    },
  )?;
  let NodeEdgeMaps { nodes, edges } = inheritance.split_parent_edge(&schedule, outputs.unwrap_present().into_map()?)?;
  Ok(MarginalBackward {
    node_states: nodes,
    backward: edges,
  })
}

struct SparseBackwardPass<'a> {
  schedule: &'a GraphSchedule<'a>,
  states: &'a PathStates<'a>,
  partition: &'a PartitionMarginalSparse,
  gtr: &'a GTR,
  branch_lengths: &'a EdgeMap<f64>,
  cancel: &'a dyn Cancel,
}

impl SparseBackwardPass<'_> {
  fn node(
    &self,
    key: GraphNodeKey,
    obs: &SparseNodeObs,
    edge_obs: Option<&SparseEdgeObs>,
    children: &[SparseBackwardOutput],
  ) -> Result<(SparseBackwardOutput, SparseBackwardOutput), Report> {
    self.cancel.check()?;
    let partition = self.partition;
    let gtr = self.gtr;

    let inheritance = &partition.inheritance;
    let children = inheritance.child_messages(self.schedule, key, children)?;
    let (msg_to_parent, no_data) = if children.is_empty() {
      (leaf_message(obs, &partition.alphabet)?, obs.ranges.non_char.clone())
    } else {
      let child_edges = child_edges(key, &children)?;
      let no_data = range_intersection_iter(child_edges.iter().map(|edge| &edge.child_no_data)).collect_vec();
      let msg = self.combine_child_messages(key, &children, &child_edges, obs, &no_data)?;
      (msg, no_data)
    };

    let (profile, outside, parent_message) = match (inheritance.parent(self.schedule, key), edge_obs) {
      (Some((_, _, edge_key)), Some(_)) => {
        let branch_length = fix_branch_length(partition.total_length, self.branch_lengths[&edge_key]);
        let msg_from_child = propagate_raw(&gtr.expQt(branch_length).t().to_owned(), &msg_to_parent);
        (
          SparseSeqDistribution::default(),
          Outside::default(),
          smallvec![SparseEdgeBackward {
            msg_to_parent,
            msg_from_child,
            child_no_data: no_data,
          }],
        )
      },
      (None, None) => {
        let profile = if children.is_empty() {
          self.singleton_root(key, obs, &msg_to_parent)?
        } else {
          msg_to_parent
        };
        (
          profile,
          Outside::equilibrium(no_data, gtr.pi(), &partition.alphabet),
          PerEdge::new(),
        )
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
        outside,
        map_changes: vec![],
      },
      parent_message,
    ));
    Ok((Some(Arc::clone(&output)), Some(output)))
  }

  fn combine_child_messages(
    &self,
    key: GraphNodeKey,
    children: &[CarriedChild<'_>],
    child_edges: &[&SparseEdgeBackward],
    obs: &SparseNodeObs,
    no_data: &[(usize, usize)],
  ) -> Result<SparseSeqDistribution, Report> {
    let sequence = self.states.node(key);
    let states = self.states;
    let partition = self.partition;
    let alphabet = &partition.alphabet;
    let child_keys = children
      .iter()
      .map(|&(child_key, edge_key, _)| (child_key, edge_key))
      .collect_vec();
    let child_messages = child_edges.iter().map(|edge| &edge.msg_from_child).collect_vec();
    let child_missing = child_edges
      .iter()
      .map(|edge| range_difference(&edge.child_no_data, &obs.ranges.non_char))
      .collect_vec();
    let n_events: usize = izip!(&child_keys, &child_messages)
      .map(|(&(_, edge_key), message)| 2 * partition.obs_edges[&edge_key].fitch_subs().len() + message.variable.len())
      .sum();

    let gapped = range_difference(&obs.ranges.non_char, no_data);
    let n_events = n_events + gapped.iter().map(|(start, end)| end - start).sum::<usize>();
    let mut events = CandidateSiteEvents::with_capacity(child_keys.len(), n_events);
    for pos in gapped.iter().flat_map(|&(start, end)| start..end) {
      events.or_insert(pos, SiteSlot::State, alphabet.gap());
    }
    for (ci, (&(_, edge_key), child_message)) in izip!(&child_keys, &child_messages).enumerate() {
      for mutation in partition.obs_edges[&edge_key].fitch_subs() {
        events.insert(mutation.pos(), SiteSlot::State, mutation.reff());
        events.insert(mutation.pos(), SiteSlot::Reference(ci), mutation.qry());
      }
      for (pos, profile) in &child_message.variable {
        events.or_insert(
          *pos,
          SiteSlot::State,
          states.parent_state(edge_key, *pos, profile.state),
        );
      }
    }
    let mut sites = events.finish();
    sites.relabel(|pos, state| own_state(alphabet, obs, pos, state));
    sites.fill_missing_references(|ci, pos, parent_state| {
      if range_contains(&child_edges[ci].child_no_data, pos) {
        if range_contains(&partition.obs_nodes[&child_keys[ci].0].ranges.gaps, pos) {
          alphabet.gap()
        } else {
          alphabet.unknown()
        }
      } else {
        let child_state = states.child_state(child_keys[ci].1, pos, parent_state);
        if alphabet.is_canonical(child_state) {
          child_state
        } else {
          parent_state
        }
      }
    });

    let missing = child_missing.iter().map(Vec::as_slice).collect_vec();
    let exclude = range_union(&[obs.ranges.non_char.clone(), no_data.to_vec()]);
    let specs = group_specs(&child_messages, &missing, None, &exclude);
    combine_messages(
      &obs.composition,
      &child_messages,
      &sites,
      alphabet,
      partition
        .inheritance
        .parent(self.schedule, key)
        .is_none()
        .then_some(self.gtr.pi()),
      &sequence,
      specs,
      partition.fold,
    )
  }

  fn singleton_root(
    &self,
    key: GraphNodeKey,
    obs: &SparseNodeObs,
    leaf: &SparseSeqDistribution,
  ) -> Result<SparseSeqDistribution, Report> {
    let mut events = CandidateSiteEvents::with_capacity(1, leaf.variable.len());
    for (pos, site) in &leaf.variable {
      events.insert(*pos, SiteSlot::State, site.state);
    }
    combine_messages(
      &obs.composition,
      &[leaf],
      &events.finish(),
      &self.partition.alphabet,
      Some(self.gtr.pi()),
      &self.states.node(key),
      iter::empty(),
      self.partition.fold,
    )
  }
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

pub(crate) fn own_state(alphabet: &Alphabet, obs: &SparseNodeObs, pos: usize, state: AsciiChar) -> AsciiChar {
  if range_contains(&obs.ranges.non_char, pos) {
    alphabet.gap()
  } else {
    state
  }
}

pub(super) fn leaf_message(obs: &SparseNodeObs, alphabet: &Alphabet) -> Result<SparseSeqDistribution, Report> {
  let mut listed = AsciiTable::<usize>::default();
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
      listed[state] += 1;
    }
    let state = chosen.unwrap_or_else(|| profile.get_one());
    variable.insert_with(*pos, state, dis.len(), |row| aview_mut1(row).assign(&dis));
  }
  let mut shared = SharedProfiles::default();
  for state in alphabet.determined() {
    let count = obs
      .composition
      .get(state)
      .unwrap_or(0)
      .checked_sub(listed[state])
      .ok_or_else(|| make_internal_report!("Listed leaf sites exceed composition for {state}"))?;
    shared.insert(state, count, alphabet.get_profile(state)?.iter().copied().collect());
  }
  Ok(SparseSeqDistribution {
    variable,
    shared: SharedTables::new(shared, []),
    log_lh: LogLh::ZERO,
  })
}
