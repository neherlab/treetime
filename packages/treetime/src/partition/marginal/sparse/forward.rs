use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::normalize::forward_log_lh_add_normalization;
use crate::partition::marginal::shared::update::MarginalForward;
use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
use crate::partition::marginal::sparse::message::{
  Operand, ProfileSpace, combine_messages, group_specs, normalize_1d_inplace, propagate_raw,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates, ReferenceSeq};
use crate::partition::marginal::sparse::reconstruct::shared_map_changes;
use crate::partition::marginal::sparse::vertex::{
  FactorSide, OutputLayout, ReadThrough, Vertex, VertexFactor, vertex_product,
};
use crate::partition::storage::sparse::{
  MissingRows, SharedTables, SiteProfile, SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseNodeObs,
  SparseNodeState, SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::{Array1, aview_mut1};
use smallvec::smallvec;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::schedule_scan::{NodeEdgeMaps, PerEdge};
use treetime_primitives::LogLh;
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
  let inheritance = partition.inheritance();
  inheritance.require_one_parent(&schedule)?;
  let states = PathStates::new(partition, &schedule)?;
  let pass = SparseForwardPass {
    schedule: &schedule,
    states: &states,
    partition,
    gtr,
    branch_lengths,
    backward,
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
  backward: &'a EdgeMap<SparseEdgeBackward>,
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
    let read_through = ReadThrough::new(partition, self.states, key, &partition.obs_nodes()[&key], &node.no_data)?;
    let (edge, from_parent) = match (backward, parent) {
      (Some(backward), Some((parent_key, edge_key, parent))) => {
        let (edge, from_parent) = self.edge(key, parent_key, edge_key, &mut node, backward, parent, &read_through)?;
        (Some(edge), Some((edge_key, from_parent)))
      },
      (None, None) => {
        node.map_changes = shared_map_changes(&node, &self.states.node(key), partition)?;
        (None, None)
      },
      _ => {
        return Err(make_internal_report!(
          "Sparse marginal forward pass received an inconsistent parent edge and parent message at node {key}"
        ));
      },
    };
    let children = partition
      .inheritance()
      .children(self.schedule, key)
      .map(|(_, child, edge)| (child, edge))
      .collect_vec();
    let (from_parent, siblings, inherited) = if children.is_empty() {
      (None, Siblings::default(), Inherited::default())
    } else {
      let inherited = self.inherited_rows(key, &node, from_parent.as_ref().map(|(_, message)| message))?;
      let siblings = self.siblings(key, &node, &read_through, &children, from_parent.as_ref())?;
      (from_parent, siblings, inherited)
    };
    let output = Arc::new((node, edge.into_iter().collect()));
    let message = ForwardMessage {
      output: Arc::clone(&output),
      from_parent,
      siblings,
      inherited,
      read_through,
    };
    Ok((output, message))
  }

  /// The message from a child propagated to its parent.
  fn propagated_child(&self, edge: GraphEdgeKey) -> SparseSeqDistribution {
    let branch_length = fix_branch_length(self.partition.total_length, self.branch_lengths[&edge]);
    propagate_raw(
      &self.gtr.expQt(branch_length).t().to_owned(),
      &self.backward[&edge].msg_to_parent,
    )
  }

  /// The messages of the children propagated to the node, and at polytomies the product of all messages arriving at
  /// the node in log space, out of which every message towards a child divides the message of that child.
  fn siblings(
    &self,
    key: GraphNodeKey,
    node: &SparseNodeState,
    read_through: &ReadThrough,
    children: &[(GraphNodeKey, GraphEdgeKey)],
    from_parent: Option<&(GraphEdgeKey, SparseSeqDistribution)>,
  ) -> Result<Siblings, Report> {
    if children.len() < 2 {
      return Ok(Siblings::default());
    }
    let propagated = children
      .iter()
      .map(|&(child, edge)| (child, edge, self.propagated_child(edge)))
      .collect_vec();
    let index = propagated
      .iter()
      .enumerate()
      .map(|(position, &(_, edge, _))| (edge, position))
      .sorted_unstable()
      .collect_vec();
    let full = if propagated.len() < DIVISION_FROM {
      None
    } else {
      let mut factors = Vec::with_capacity(propagated.len() + 1);
      if let Some((edge, message)) = from_parent {
        factors.push(VertexFactor::new(message, FactorSide::Parent { edge: *edge }));
      }
      factors.extend(propagated.iter().map(|entry| child_factor(entry, self.backward)));
      // In log space, no state underflows, so that dividing out any one child is exact.
      Some(vertex_product(
        &self.vertex(key, node, read_through),
        &factors,
        None,
        None,
        ProfileSpace::LogProbability,
      )?)
    };
    Ok(Siblings {
      propagated,
      index,
      full,
    })
  }

  fn vertex<'v>(&'v self, key: GraphNodeKey, node: &'v SparseNodeState, read_through: &'v ReadThrough) -> Vertex<'v> {
    Vertex {
      partition: self.partition,
      states: self.states,
      key,
      obs: read_through.obs(&self.partition.obs_nodes()[&key]),
      no_data: &node.no_data,
      read_through: read_through.ranges(),
    }
  }

  /// The rows towards the children on the ranges where the subtree of the node has no data: the message from its
  /// parent, or ones at a root. Every row is normalized with the number of positions it stands for, so that the
  /// messages to the children keep the likelihood of these ranges. Computed once for all children.
  ///
  /// The counts are those of the message from the parent: no state changes on ranges without data. Only a root counts
  /// its reference states.
  fn inherited_rows(
    &self,
    key: GraphNodeKey,
    node: &SparseNodeState,
    from_parent: Option<&SparseSeqDistribution>,
  ) -> Result<Inherited, Report> {
    if node.no_data.is_empty() {
      return Ok(Inherited::default());
    }
    let alphabet = &self.partition.alphabet;
    let rows = if let Some(message) = from_parent {
      MissingRows::within(message, &node.no_data)?
    } else {
      let ones: SiteProfile = smallvec![1.0; self.gtr.pi().len()];
      let rows = MissingRows::uniform(&node.no_data, &ones, alphabet);
      let counts = self
        .states
        .node(key)
        .count_reference_states(alphabet, &node.no_data, &[]);
      rows.map_counts(|state| {
        alphabet
          .canonical()
          .position(|canonical| canonical == state)
          .map_or(0, |index| counts[index])
      })
    };
    let mut log_lh = LogLh::ZERO;
    let rows = rows.map_rows(|dis, count| {
      let mut dis = SiteProfile::from(dis);
      let normalization = normalize_1d_inplace(aview_mut1(&mut dis), count.to_f64_exact());
      log_lh = forward_log_lh_add_normalization(log_lh, normalization);
      dis
    });
    Ok(Inherited { rows, log_lh })
  }

  /// The conditional likelihood of the data outside the subtree of the child, at the parent and without the prior:
  /// the product of the message from the parent and the messages from the other children. Where the parent has no
  /// data, the rows are those the parent inherits.
  fn msg_to_child(
    &self,
    parent_key: GraphNodeKey,
    edge_key: GraphEdgeKey,
    edge_child: GraphNodeKey,
    message: &ForwardMessage,
  ) -> Result<SparseSeqDistribution, Report> {
    let parent = &message.output.0;
    let obs = &self.partition.obs_nodes()[&parent_key];
    let left_out = &self.backward[&edge_key];
    let factors = message
      .siblings
      .factors(edge_key, message.from_parent.as_ref(), self.backward)?;
    let layout = OutputLayout {
      tables: &left_out.msg_to_parent.shared.ranged,
      no_data: &left_out.child_no_data,
    };
    let mut msg = vertex_product(
      &self.vertex(parent_key, parent, &message.read_through),
      &factors,
      Some(layout),
      None,
      ProfileSpace::Probability,
    )?;
    self.list_child_sites(&mut msg, parent_key, edge_key, edge_child)?;
    // Where the parent has no state, a row stands for the state of the child.
    msg.variable.relabel(|pos, state| {
      if range_contains(&obs.ranges.non_char, pos) {
        self.states.likelihood_child_state(edge_key, pos, state)
      } else {
        state
      }
    });
    let Inherited { rows, log_lh } = &message.inherited;
    if rows.variable.len() > 0 || !rows.ranged.tables().is_empty() {
      msg.variable.merge(&rows.variable);
      let default = std::mem::take(&mut msg.shared.default);
      let ranged = msg
        .shared
        .ranged
        .tables()
        .iter()
        .chain(rows.ranged.tables())
        .cloned()
        .collect_vec();
      msg.shared = SharedTables::new(default, ranged);
    }
    msg.log_lh += *log_lh;
    Ok(msg)
  }

  /// Gives every site that the child lists, or where the edge to the child changes the state, a row of its own in the
  /// message towards the child, so that both sides of the edge agree on which sites the shared rows stand for. The
  /// row is the shared row of the state of the parent, which then stands for one site less.
  fn list_child_sites(
    &self,
    msg: &mut SparseSeqDistribution,
    parent_key: GraphNodeKey,
    edge_key: GraphEdgeKey,
    edge_child: GraphNodeKey,
  ) -> Result<(), Report> {
    let backward = &self.backward[&edge_key];
    let points = backward
      .msg_to_parent
      .variable
      .keys()
      .copied()
      .chain(
        self
          .states
          .edge_changes(edge_child)
          .iter()
          .filter(|&&(_, upper, _)| self.partition.alphabet.is_canonical(upper))
          .map(|&(pos, _, _)| pos),
      )
      .filter(|&pos| !msg.variable.contains_key(pos) && !range_contains(&backward.child_no_data, pos))
      .sorted_unstable()
      .dedup()
      .map(|pos| (pos, pos + 1))
      .collect_vec();
    if points.is_empty() {
      return Ok(());
    }
    let mut listed = VarPosMap::with_capacity(points.len());
    let mut missing = None;
    self
      .states
      .node(parent_key)
      .for_each_ancestral_state(&points, &mut |pos, state| {
        let profiles = match msg.shared.ranged.index_at(pos) {
          Some(table) => msg.shared.ranged.profiles_mut(table),
          None => &mut msg.shared.default,
        };
        match profiles.take_one(state) {
          Some(dis) => listed.insert(pos, state, &dis),
          None => missing = missing.or(Some((pos, state))),
        }
      });
    if let Some((pos, state)) = missing {
      return Err(make_internal_report!(
        "Position {pos} of state {state} has no shared row left in the message towards the child"
      ));
    }
    msg.variable.merge(&listed);
    Ok(())
  }

  #[expect(clippy::too_many_arguments, reason = "the inputs of one edge of the forward pass")]
  fn edge(
    &self,
    key: GraphNodeKey,
    parent_key: GraphNodeKey,
    edge_key: GraphEdgeKey,
    node: &mut SparseNodeState,
    backward: &SparseEdgeBackward,
    parent_message: &ForwardMessage,
    read_through: &ReadThrough,
  ) -> Result<(SparseEdgeForwardOut, SparseSeqDistribution), Report> {
    let parent = &parent_message.output.0;
    let partition = self.partition;
    let gtr = self.gtr;
    let alphabet = &partition.alphabet;
    let obs = &partition.obs_nodes()[&key];
    let edge_obs = &partition.obs_edges()[&edge_key];
    let parent_obs = &partition.obs_nodes()[&parent_key];

    let side = EdgeSide {
      states: self.states,
      edge: edge_key,
      child_obs: obs,
    };
    let msg_to_child = self.msg_to_child(parent_key, edge_key, key, parent_message)?;

    let changes = self.states.edge_changes(key);
    let n_events = 3 * changes.len() + 2 * (msg_to_child.variable.len() + backward.msg_to_parent.variable.len());
    let mut events = CandidateSiteEvents::with_capacity(2, n_events);
    for &(pos, upper, lower) in changes {
      if !alphabet.is_canonical(upper) || !alphabet.is_canonical(lower) {
        continue;
      }
      events.insert(pos, SiteSlot::State, lower);
      events.or_insert(pos, SiteSlot::Reference(0), upper);
      events.or_insert(pos, SiteSlot::Reference(1), lower);
    }
    for (pos, profile) in &msg_to_child.variable {
      if !range_contains(&backward.child_no_data, *pos) {
        let state = if range_contains(&parent_obs.ranges.non_char, *pos) {
          profile.state
        } else {
          self.states.likelihood_child_state(edge_key, *pos, profile.state)
        };
        events.or_insert(*pos, SiteSlot::State, state);
        events.or_insert(*pos, SiteSlot::Reference(0), profile.state);
      }
    }
    for (pos, profile) in &backward.msg_to_parent.variable {
      events.or_insert(*pos, SiteSlot::State, profile.state);
      events.or_insert(
        *pos,
        SiteSlot::Reference(0),
        self.states.likelihood_parent_state(edge_key, *pos, profile.state),
      );
      events.or_insert(*pos, SiteSlot::Reference(1), profile.state);
    }
    let likelihood_obs = read_through.obs(obs);
    let mut sites = events.finish();
    sites.relabel(|pos, state| own_state(alphabet, likelihood_obs, pos, state));
    let points = sites
      .iter()
      .filter(|&(pos, _, _)| range_contains(read_through.ranges(), pos))
      .map(|(pos, _, _)| (pos, pos + 1))
      .collect_vec();
    if !points.is_empty() {
      let mut read = Vec::with_capacity(points.len());
      self
        .states
        .node(key)
        .for_each_ancestral_state(&points, &mut |pos, state| read.push((pos, state)));
      let mut read = read.into_iter().peekable();
      sites.relabel(|pos, state| {
        while read.next_if(|&(at, _)| at < pos).is_some() {}
        read.next_if(|&(at, _)| at == pos).map_or(state, |(_, found)| found)
      });
    }
    let own = self.states.node(key);

    let branch_length = fix_branch_length(partition.total_length, self.branch_lengths[&edge_key]);
    let transition = gtr.expQt(branch_length);
    let msg_from_parent = propagate_raw(&transition.t().to_owned(), &msg_to_child);
    let messages = [&msg_from_parent, &backward.msg_to_parent];
    let layers = messages.map(|message| &message.shared.ranged);
    let operands = messages.map(Operand::multiply);
    let specs = group_specs(&layers, &[&[], &[]], Some(1), &backward.child_no_data);
    node.profile = combine_messages(
      &likelihood_obs.composition,
      &operands,
      &sites,
      alphabet,
      Some(gtr.pi()),
      &ReferenceSeq(self.states.node(key)),
      specs,
      partition.fold,
      ProfileSpace::Probability,
    )?;
    node.profile.log_lh += unobserved_log_lh(&msg_to_child, &backward.child_no_data, gtr.pi());

    node.map_changes = shared_map_changes(node, &own, partition)?;
    let subs_ml = compute_ml_subs_for_nodes(alphabet, &side, parent, parent_obs, node, edge_obs, backward)?;

    let messages = SparseEdgeForward {
      msg_to_child,
      branch_length,
      resolved_indels: resolve_indels(&edge_obs.indels, parent, node, alphabet),
    };
    Ok((SparseEdgeForwardOut { messages, subs_ml }, msg_from_parent))
  }
}

/// The log-likelihood of the rows of a message towards a child on the ranges where the subtree of the child has no
/// data: there the posterior of the child is the propagated message times the prior, which sums to the message times
/// the prior. It does not depend on the length of the edge, so the edge profile pairs leave these rows out.
pub(crate) fn unobserved_log_lh(
  msg_to_child: &SparseSeqDistribution,
  child_no_data: &[(usize, usize)],
  pi: &Array1<f64>,
) -> LogLh {
  let log_total = |dis: &[f64]| izip!(dis, pi).map(|(&value, &p)| value * p).sum::<f64>().ln();
  let mut log_lh = LogLh::ZERO;
  for &(start, end) in child_no_data {
    for (_, site) in msg_to_child.variable.profiles_in_range(start, end) {
      log_lh += LogLh::new(log_total(site.dis));
    }
  }
  for table in msg_to_child.shared.ranged.tables() {
    if table
      .ranges
      .first()
      .is_some_and(|&(start, _)| range_contains(child_no_data, start))
    {
      for shared in table.profiles.iter().filter(|shared| shared.count > 0) {
        log_lh += LogLh::new(shared.count.to_f64_exact() * log_total(&shared.dis));
      }
    }
  }
  log_lh
}

type SparseForwardOutput = Arc<(SparseNodeState, PerEdge<SparseEdgeForwardOut>)>;

/// What a node passes to its children: its result, the messages from its parent and from its children propagated to
/// it, and the rows it inherits on ranges where its subtree has no data. All but the result are dropped once the
/// children have used them.
struct ForwardMessage {
  output: SparseForwardOutput,
  from_parent: Option<(GraphEdgeKey, SparseSeqDistribution)>,
  siblings: Siblings,
  inherited: Inherited,
  read_through: ReadThrough,
}

/// The number of children from which the messages towards the children divide one child out of the product of all
/// messages at the node instead of multiplying the messages of all other children.
pub(crate) const DIVISION_FROM: usize = 4;

/// The messages of the children of a node propagated to it, empty unless it has more than one child. At polytomies,
/// also the product of all messages arriving at the node, in log space.
#[derive(Default)]
struct Siblings {
  propagated: Vec<(GraphNodeKey, GraphEdgeKey, SparseSeqDistribution)>,
  /// The position in `propagated` of every edge to a child, sorted by edge. Not an `EdgeMap`, whose storage grows with
  /// the largest edge key in the graph.
  index: Vec<(GraphEdgeKey, usize)>,
  full: Option<SparseSeqDistribution>,
}

fn child_factor<'s>(
  (child, edge, message): &'s (GraphNodeKey, GraphEdgeKey, SparseSeqDistribution),
  backward: &'s EdgeMap<SparseEdgeBackward>,
) -> VertexFactor<'s> {
  VertexFactor::new(
    message,
    FactorSide::Child {
      child: *child,
      edge: *edge,
      no_data: &backward[edge].child_no_data,
    },
  )
}

impl Siblings {
  /// The factors of the message towards the child on the edge: the message from the parent and the messages of all
  /// other children, or the product of all messages at the node with the message of the child divided out.
  fn factors<'s>(
    &'s self,
    edge_key: GraphEdgeKey,
    from_parent: Option<&'s (GraphEdgeKey, SparseSeqDistribution)>,
    backward: &'s EdgeMap<SparseEdgeBackward>,
  ) -> Result<Vec<VertexFactor<'s>>, Report> {
    let parent = from_parent.map(|(edge, message)| VertexFactor::new(message, FactorSide::Parent { edge: *edge }));
    if self.propagated.is_empty() {
      return Ok(parent.into_iter().collect());
    }
    let index = self
      .index
      .binary_search_by_key(&edge_key, |&(edge, _)| edge)
      .ok()
      .map(|found| self.index[found].1)
      .ok_or_else(|| make_internal_report!("Edge {edge_key} is not an edge to a child"))?;
    match &self.full {
      None => Ok(
        parent
          .into_iter()
          .chain(
            self
              .propagated
              .iter()
              .filter(|&&(_, edge, _)| edge != edge_key)
              .map(|entry| child_factor(entry, backward)),
          )
          .collect(),
      ),
      Some(full) => Ok(vec![
        VertexFactor::new(full, FactorSide::Vertex).in_log_space(),
        child_factor(&self.propagated[index], backward).divided(),
      ]),
    }
  }
}

#[derive(Default)]
struct Inherited {
  rows: MissingRows,
  /// The normalizations of the rows, weighted with the positions they stand for.
  log_lh: LogLh,
}

struct SparseEdgeForwardOut {
  messages: SparseEdgeForward,
  subs_ml: Vec<Sub>,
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
