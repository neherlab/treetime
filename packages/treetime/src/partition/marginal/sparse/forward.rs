use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::normalize::{forward_log_lh_add_normalization, forward_log_lh_remove_child};
use crate::partition::marginal::shared::update::MarginalForward;
use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
use crate::partition::marginal::sparse::message::{
  Factor, combine_messages, divide_out_prior, divide_out_site, group_specs, normalize_1d_inplace, propagate_raw,
  propagate_rows,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates};
use crate::partition::marginal::sparse::reconstruct::shared_map_changes;
use crate::partition::storage::sparse::{
  MissingRows, SharedProfiles, SharedTable, SharedTables, SiteProfile, SparseEdgeBackward, SparseEdgeForward,
  SparseEdgeObs, SparseNodeObs, SparseNodeState, SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::Itertools;
use ndarray::{Array1, aview_mut1};
use smallvec::smallvec;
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
    |key, (node, backward), parents: PerEdge<Option<Arc<ForwardMessage>>>| {
      let Some(node) = node else {
        return Ok((None, None));
      };
      let parent = inheritance.parent_message(&schedule, key, &parents)?;
      let (output, message) = pass.node(
        key,
        node,
        backward,
        parent.map(|(parent_key, edge_key, parent)| (parent_key, edge_key, &**parent)),
      )?;
      Ok((Some(output), Some(Arc::new(message))))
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
    parent: Option<(GraphNodeKey, GraphEdgeKey, &ForwardMessage)>,
  ) -> Result<(SparseForwardOutput, ForwardMessage), Report> {
    self.cancel.check()?;
    let partition = self.partition;
    let edge = match (backward, parent) {
      (Some(backward), Some((parent_key, edge_key, parent))) => {
        Some(self.edge(key, parent_key, edge_key, &mut node, backward, parent)?)
      },
      (None, None) => {
        node.map_changes = shared_map_changes(&node, &self.states.node(key), partition)?;
        None
      },
      _ => {
        return Err(make_internal_report!(
          "Sparse marginal forward pass received an inconsistent parent edge and parent message at node {key}"
        ));
      },
    };
    let inherited = self.inherited_rows(key, &node, edge.as_ref());
    let output = Arc::new((node, edge.into_iter().collect()));
    let message = ForwardMessage {
      output: Arc::clone(&output),
      inherited,
    };
    Ok((output, message))
  }

  /// The rows towards the children on the ranges where the subtree of the node has no data: the message of its parent
  /// edge propagated to the node, or the flat identity factor at a root. Computed once for all children.
  fn inherited_rows(
    &self,
    key: GraphNodeKey,
    node: &SparseNodeState,
    edge: Option<&SparseEdgeForwardOut>,
  ) -> MissingRows {
    let has_children = self.partition.inheritance.children(self.schedule, key).next().is_some();
    if !has_children || node.no_data.is_empty() {
      return MissingRows::default();
    }
    let gtr = self.gtr;
    if let Some(edge) = edge {
      propagate_rows(
        &edge.messages.msg_to_child,
        &node.no_data,
        &gtr.expQt(edge.messages.branch_length),
      )
    } else {
      let n_states = gtr.pi().len();
      let flat: SiteProfile = smallvec![1.0 / n_states.to_f64_exact(); n_states];
      MissingRows::uniform(&node.no_data, &flat, &self.partition.alphabet)
    }
  }

  fn edge(
    &self,
    key: GraphNodeKey,
    parent_key: GraphNodeKey,
    edge_key: GraphEdgeKey,
    node: &mut SparseNodeState,
    backward: &SparseEdgeBackward,
    parent_message: &ForwardMessage,
  ) -> Result<SparseEdgeForwardOut, Report> {
    let parent = &parent_message.output.0;
    let partition = self.partition;
    let gtr = self.gtr;
    let alphabet = &partition.alphabet;
    let obs = &partition.obs_nodes[&key];
    let edge_obs = &partition.obs_edges[&edge_key];
    let parent_obs = &partition.obs_nodes[&parent_key];

    let side = EdgeSide {
      states: self.states,
      edge: edge_key,
      child_obs: obs,
    };
    let msg_to_child = compute_msg_to_child(
      alphabet,
      gtr.pi(),
      &side,
      (parent, &self.states.node(parent_key)),
      parent_obs,
      edge_obs,
      backward,
      &parent_message.inherited,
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
        let state = if range_contains(&parent_obs.ranges.non_char, *pos) {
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
    let transition = gtr.expQt(branch_length);
    let msg_from_parent = propagate_raw(&transition.t().to_owned(), &msg_to_child);
    let messages = [&msg_from_parent, &backward.msg_to_parent];
    let specs = group_specs(&messages, &[&[], &[]], Some(1), &backward.child_no_data);
    node.profile = combine_messages(
      &obs.composition,
      &messages,
      &sites,
      alphabet,
      Some(gtr.pi()),
      &own,
      specs,
      partition.fold,
    )?;

    node.map_changes = shared_map_changes(node, &own, partition)?;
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

/// What a node passes to its children: its result and the rows it inherits on ranges where its subtree has no data.
/// The rows are dropped once the children have used them.
struct ForwardMessage {
  output: SparseForwardOutput,
  inherited: MissingRows,
}

struct SparseEdgeForwardOut {
  messages: SparseEdgeForward,
  subs_ml: Vec<Sub>,
}

/// The conditional likelihood of the data outside the subtree of the child, at the parent and without the prior.
///
/// Every row is the parent posterior divided by the prior and, where the subtree of the child has data, by the message
/// from the child. Where the parent has no data either, the rows are those the parent inherits. Every shared row
/// keeps the number of reference positions it stands for. Only rows where the subtree of the child has data add to the
/// log-likelihood of the edge.
#[expect(clippy::too_many_arguments, reason = "the inputs of one edge message")]
fn compute_msg_to_child(
  alphabet: &Alphabet,
  pi: &Array1<f64>,
  side: &EdgeSide<'_>,
  (parent, parent_sequence): (&SparseNodeState, &dyn NodeSeq),
  parent_obs: &SparseNodeObs,
  edge_obs: &SparseEdgeObs,
  backward: &SparseEdgeBackward,
  inherited: &MissingRows,
) -> Result<SparseSeqDistribution, Report> {
  let child_dis = &backward.msg_from_child;
  let child_no_data = &backward.child_no_data;
  let child_has_data = |pos: usize| !range_contains(child_no_data, pos);
  let n_events = 2 * (edge_obs.fitch_subs().len() + parent.profile.variable.len() + child_dis.variable.len());
  let mut events = CandidateSiteEvents::with_capacity(1, n_events);
  for mutation in edge_obs.fitch_subs() {
    events.insert(mutation.pos(), SiteSlot::Reference(0), mutation.qry());
    events.insert(mutation.pos(), SiteSlot::State, mutation.reff());
  }
  let parent_has_state = |pos: usize| !range_contains(&parent_obs.ranges.non_char, pos);
  for (pos, profile) in &parent.profile.variable {
    events.or_insert(*pos, SiteSlot::Reference(0), profile.state);
    events.or_insert(*pos, SiteSlot::State, profile.state);
  }
  for (pos, profile) in &child_dis.variable {
    if child_has_data(*pos) {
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

  let mut rows = ExcludeChild {
    pi,
    delta_ll: LogLh::ZERO,
  };
  let mut variable = Vec::with_capacity(sites.len() + inherited.variable.len());
  let mut removed = AsciiTable::<usize>::default();
  for (pos, parent_state, child_state) in sites.iter() {
    let reference = child_state[0].ok_or_else(|| make_internal_report!("Position {pos} has no child state"))?;
    let child_state = if side.child_has_state(pos) {
      side.states.child_state(side.edge, pos, parent_state)
    } else {
      reference
    };
    let numerator = parent
      .profile
      .profile_at(pos, parent_state)
      .ok_or_else(|| make_internal_report!("Position {pos} has no posterior of state {parent_state}"))?;
    let divisor = if child_has_data(pos) {
      Some(child_dis.profile_at(pos, child_state).ok_or_else(|| {
        make_internal_report!("Position {pos} has no profile of state {child_state} in the child message")
      })?)
    } else {
      None
    };
    let dis = rows.row(numerator, divisor, 1);
    if parent_has_state(pos) {
      variable.push((pos, parent_state, dis));
      removed[parent_state] += 1;
    } else {
      variable.push((pos, child_state, dis));
    }
  }
  variable.extend(
    inherited
      .variable
      .iter()
      .map(|(&pos, site)| (pos, site.state, SiteProfile::from(site.dis))),
  );
  variable.sort_unstable_by_key(|&(pos, _, _)| pos);
  let listed = variable.iter().map(|&(pos, _, _)| pos).collect_vec();

  let mut ranged = Vec::new();
  let messages = [&parent.profile, child_dis];
  for spec in group_specs(&messages, &[&[], child_no_data], None, &parent.no_data) {
    let start = spec.ranges[0].0;
    let child_missing = spec
      .factors
      .iter()
      .any(|&(message, factor)| message == 1 && factor == Factor::Missing);
    let counts = parent_sequence.count_states(alphabet, &spec.ranges, &listed);
    let posterior = parent.profile.shared.at(start);
    let child_shared = child_dis.shared.at(start);
    let mut profiles = SharedProfiles::default();
    for (state, &count) in alphabet.canonical().zip(&counts) {
      let numerator = posterior.get(state).ok_or_else(|| {
        make_internal_report!("Position {start} has no shared profile of state {state} in the posterior")
      })?;
      let divisor = if child_missing {
        None
      } else {
        Some(
          child_shared
            .get(state)
            .map(|shared| shared.dis.as_slice())
            .ok_or_else(|| {
              make_internal_report!("Position {start} has no shared profile of state {state} in the child message")
            })?,
        )
      };
      removed[state] += count;
      profiles.insert(state, count, rows.row(&numerator.dis, divisor, count));
    }
    ranged.push(SharedTable {
      ranges: spec.ranges.into(),
      profiles,
    });
  }
  let mut default = SharedProfiles::default();
  for shared in parent.profile.shared.default.iter() {
    let state = shared.state;
    let count = parent_obs
      .composition
      .get(state)
      .ok_or_else(|| make_internal_report!("Shared state {state} has no count"))?
      .checked_sub(removed[state])
      .ok_or_else(|| make_internal_report!("Removed sites exceed parent composition for {state}"))?;
    let divisor = &child_dis.shared.default[state].dis;
    default.insert(state, count, rows.row(&shared.dis, Some(divisor), count));
  }
  for table in inherited.ranged.tables() {
    let counts = parent_sequence.count_reference_states(alphabet, &table.ranges, &listed);
    let mut profiles = SharedProfiles::default();
    for shared in table.profiles.iter() {
      let count = alphabet
        .canonical()
        .position(|state| state == shared.state)
        .map_or(0, |index| counts[index]);
      profiles.insert(shared.state, count, shared.dis.clone());
    }
    ranged.push(SharedTable {
      ranges: Arc::clone(&table.ranges),
      profiles,
    });
  }

  let mut seq_dis = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(variable.len()),
    shared: SharedTables::new(default, ranged),
    log_lh: forward_log_lh_remove_child(parent.profile.log_lh, backward.msg_from_child.log_lh) + rows.delta_ll,
  };
  for (pos, state, dis) in variable {
    seq_dis.variable.insert(pos, state, &dis);
  }
  Ok(seq_dis)
}

/// The one row operation of the message towards a child, for explicit sites and shared rows alike.
struct ExcludeChild<'a> {
  pi: &'a Array1<f64>,
  delta_ll: LogLh,
}

impl ExcludeChild<'_> {
  /// Divides a posterior row by the prior and by the message from the child, and normalizes it. The row adds to the
  /// log-likelihood of the edge with the multiplicity of its sites if the child has data there.
  fn row(&mut self, posterior: &[f64], child: Option<&[f64]>, multiplicity: usize) -> SiteProfile {
    let mut dis = SiteProfile::from(posterior);
    divide_out_prior(&mut dis, self.pi);
    let weight = match child {
      Some(divisor) => {
        dis = divide_out_site(&dis, divisor);
        multiplicity.to_f64_exact()
      },
      None => 0.0,
    };
    let normalization = normalize_1d_inplace(aview_mut1(&mut dis), weight);
    self.delta_ll = forward_log_lh_add_normalization(self.delta_ll, normalization);
    dis
  }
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
      let resolved = node.listed_map_state(pos, original, alphabet);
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
      if range_contains(&parent_obs.ranges.non_char, pos)
        || range_contains(&child_obs.ranges.non_char, pos)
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
      let parent_state = parent.listed_map_state(pos, reference, alphabet);
      let child_state = child.listed_map_state(pos, side.states.child_state(side.edge, pos, reference), alphabet);
      (parent_state != child_state && alphabet.is_canonical(parent_state) && alphabet.is_canonical(child_state))
        .then(|| Sub::new(parent_state, pos, child_state))
    })
    .collect()
}

struct EdgeSide<'s> {
  states: &'s PathStates<'s>,
  edge: GraphEdgeKey,
  child_obs: &'s SparseNodeObs,
}

impl EdgeSide<'_> {
  fn child_has_state(&self, pos: usize) -> bool {
    !range_contains(&self.child_obs.ranges.non_char, pos)
  }
}
