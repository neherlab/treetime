use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::shared::normalize::forward_log_lh_add_normalization;
use crate::partition::marginal::shared::update::MarginalForward;
use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
use crate::partition::marginal::sparse::message::{
  Operand, ProfileSpace, combine_messages, group_specs, normalize_1d_inplace, product_merge_match, propagate_raw,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{PathStates, ReferenceSeq};
use crate::partition::marginal::sparse::primitive_profile::{scope, with_context};
use crate::partition::marginal::sparse::reconstruct::shared_map_changes;
use crate::partition::marginal::sparse::vertex::{
  FactorSide, ReadThrough, Vertex, VertexFactor, divisor_spread, fold_saturated_at, pass_saturation_enabled,
  saturation_gap, vertex_product, vertex_product_saturated,
};
use crate::partition::storage::composition_index::{CompositionIndex, CompositionMode};
use crate::partition::storage::sparse::{
  MissingRows, ProfileDict, ProfileMatch, RangedTables, SharedProfiles, SharedTables, SiteProfile, SparseEdgeBackward,
  SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState, SparseSeqDistribution,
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
    with_context("forward", 1, || {
      propagate_raw(
        &self.gtr.expQt(branch_length).t().to_owned(),
        &self.backward[&edge].msg_to_parent,
      )
    })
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
      let vertex = self.vertex(key, node, read_through);
      let gap = saturation_gap(self.partition.fold);
      let spread = if pass_saturation_enabled() {
        propagated
          .iter()
          .map(|(_, _, message)| divisor_spread(message))
          .fold(0.0, f64::max)
      } else {
        f64::INFINITY
      };
      let saturated_below = spread.is_finite().then_some(gap - spread);
      // In log space, no state underflows, so that dividing out any one child is exact.
      let mut full = with_context("forward_full", factors.len(), || {
        vertex_product_saturated(&vertex, &factors, None, ProfileSpace::LogProbability, saturated_below)
      })?;
      if spread.is_finite() {
        with_context("forward_full", 0, || {
          scope("FoldSaturated", full.variable.len(), || {
            let _ = fold_saturated_at(
              &mut full,
              gap - spread,
              &vertex.obs.ranges.non_char,
              &ReferenceSeq(self.states.node(key)),
              &self.partition.alphabet,
            );
          });
        });
      }
      Some(full)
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
  fn inherited_rows(
    &self,
    key: GraphNodeKey,
    node: &SparseNodeState,
    from_parent: Option<&SparseSeqDistribution>,
  ) -> Result<Inherited, Report> {
    if node.no_data.is_empty() {
      return Ok(Inherited::default());
    }
    with_context("forward", 0, || {
      scope("Inherited", node.no_data.len(), || {
        let alphabet = &self.partition.alphabet;
        let mut log_lh = LogLh::ZERO;
        if let Some(message) = from_parent {
          let mut variable = VarPosMap::default();
          let mut listed = Vec::new();
          for &(start, end) in node.no_data.iter() {
            for (pos, site) in message.variable.profiles_in_range(start, end) {
              listed.push(pos);
              let mut dis = SiteProfile::from(site.dis);
              let normalization = normalize_1d_inplace(aview_mut1(&mut dis), 1.0);
              log_lh = forward_log_lh_add_normalization(log_lh, normalization);
              variable.insert(pos, site.state, &dis);
            }
          }
          let (default_ranges, table_ranges) = message.shared.ranged.partition_domain(&node.no_data);
          // Use exact bit-identical sharing only in the inherited intermediate so approximate folding happens at most once
          // against the final representative in `msg_to_child` (prevents chained 2*eps drift).
          let mut dict = ProfileDict::new(ProfileMatch::ExactBits);
          let mut out_spans: Vec<(usize, usize, usize)> = Vec::new();
          let node_seq = self.states.node(key);
          let mut normalize_piece = |ranges: &[(usize, usize)], src: &SharedProfiles| -> Result<(), Report> {
            if ranges.is_empty() {
              return Ok(());
            }
            let counts = scope("Counts", ranges.len(), || {
              node_seq.count_ancestral_states(alphabet, ranges, &listed)
            })?;
            let mut profiles = SharedProfiles::default();
            for entry in src.iter() {
              let count = alphabet
                .canonical()
                .position(|c| c == entry.state)
                .map_or(0, |index| counts[index]);
              let mut dis = entry.dis.clone();
              let normalization = normalize_1d_inplace(aview_mut1(&mut dis), count.to_f64_exact());
              log_lh = forward_log_lh_add_normalization(log_lh, normalization);
              profiles.insert(entry.state, dis);
            }
            let (id, _) = dict.find_or_insert(profiles);
            for &(start, end) in ranges {
              out_spans.push((start, end, id));
            }
            Ok(())
          };
          normalize_piece(&default_ranges, &message.shared.default)?;
          for (id, ranges) in &table_ranges {
            normalize_piece(ranges, message.shared.ranged.profile(*id))?;
          }
          let rows = MissingRows {
            variable,
            ranged: RangedTables::from_unsorted_spans(dict.into_profiles(), out_spans),
          };
          Ok(Inherited { rows, log_lh })
        } else {
          let mut uniform: SiteProfile = smallvec![1.0; self.gtr.pi().len()];
          let counts = scope("Counts", node.no_data.len(), || {
            self.states.node(key).count_ancestral_states(alphabet, &node.no_data, &[])
          })?;
          let total: usize = counts.iter().sum();
          let normalization = normalize_1d_inplace(aview_mut1(&mut uniform), total.to_f64_exact());
          log_lh = forward_log_lh_add_normalization(log_lh, normalization);
          let rows = MissingRows::uniform(&node.no_data, &uniform, alphabet);
          Ok(Inherited { rows, log_lh })
        }
      })
    })
  }

  /// The conditional likelihood of the data outside the subtree of the child, at the parent and without the prior:
  /// the product of the message from the parent and the messages from the other children. Where the parent has no
  /// data, the rows are those the parent inherits.
  fn msg_to_child(
    &self,
    parent_key: GraphNodeKey,
    edge_key: GraphEdgeKey,
    message: &ForwardMessage,
  ) -> Result<SparseSeqDistribution, Report> {
    let parent = &message.output.0;
    let obs = &self.partition.obs_nodes()[&parent_key];
    let factors = message
      .siblings
      .factors(edge_key, message.from_parent.as_ref(), self.backward)?;
    let kind = if message.siblings.full.is_some() {
      "forward_div"
    } else {
      "forward_direct"
    };
    let saturated_below = (message.siblings.full.is_none() && factors.len() >= 2 && pass_saturation_enabled())
      .then(|| saturation_gap(self.partition.fold));
    let mut msg = with_context(kind, factors.len(), || {
      if saturated_below.is_some() {
        vertex_product_saturated(
          &self.vertex(parent_key, parent, &message.read_through),
          &factors,
          None,
          ProfileSpace::Probability,
          saturated_below,
        )
      } else {
        vertex_product(
          &self.vertex(parent_key, parent, &message.read_through),
          &factors,
          None,
          ProfileSpace::Probability,
        )
      }
    })?;
    // Where the parent has no state, a row stands for the state of the child.
    msg.variable.relabel(|pos, state| {
      if range_contains(&obs.ranges.non_char, pos) {
        self.states.likelihood_child_state(edge_key, pos, state)
      } else {
        state
      }
    });
    let Inherited { rows, log_lh } = &message.inherited;
    if rows.variable.len() > 0 || !rows.ranged.is_empty() {
      msg.variable.merge(&rows.variable);
      let default = std::mem::take(&mut msg.shared.default);
      let ranged = RangedTables::merge_disjoint_with(
        &msg.shared.ranged,
        &rows.ranged,
        &default,
        product_merge_match(self.partition.fold),
      );
      msg.shared = SharedTables::with_ranged(default, ranged);
    }
    msg.log_lh += *log_lh;
    Ok(msg)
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
    let msg_to_child = self.msg_to_child(parent_key, edge_key, parent_message)?;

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
    let points: Vec<usize> = sites
      .iter()
      .filter(|&(pos, _, _)| range_contains(read_through.ranges(), pos))
      .map(|(pos, _, _)| pos)
      .collect();
    if !points.is_empty() {
      sites.relabel_sorted_points(&points, |pts, visit| {
        self.states.node(key).for_each_ancestral_point(pts, visit);
      });
    }
    let own = self.states.node(key);

    let branch_length = fix_branch_length(partition.total_length, self.branch_lengths[&edge_key]);
    let transition = gtr.expQt(branch_length);
    let msg_from_parent = with_context("forward_edge", 1, || {
      propagate_raw(&transition.t().to_owned(), &msg_to_child)
    });
    let messages = [&msg_from_parent, &backward.msg_to_parent];
    let layers = messages.map(|message| &message.shared.ranged);
    let operands = messages.map(Operand::multiply);
    node.profile = with_context("forward_edge", 2, || {
      let specs = group_specs(&layers, &[&[], &[]], &backward.child_no_data);
      combine_messages(
        &likelihood_obs.composition,
        &operands,
        &sites,
        alphabet,
        Some(gtr.pi()),
        &ReferenceSeq(self.states.node(key)),
        specs,
        partition.fold,
        ProfileSpace::Probability,
      )
    })?;
    let composition = partition.cached_composition_index()?;
    node.profile.log_lh += with_context("forward_edge", 0, || {
      scope("Unobserved", backward.child_no_data.len(), || {
        unobserved_log_lh(
          &msg_to_child,
          &backward.child_no_data,
          gtr.pi(),
          alphabet,
          &composition,
          parent_key,
        )
      })
    })?;

    node.map_changes = shared_map_changes(node, &own, partition)?;
    let subs_ml = compute_ml_subs_for_nodes(alphabet, &side, parent, parent_obs, node, edge_obs, backward)?;

    let gained = self.states.insertion_changes(key);
    let insertion_changes = (!gained.is_empty()).then(|| Box::from(gained));
    let messages = SparseEdgeForward {
      msg_to_child,
      branch_length,
      resolved_indels: resolve_indels(&edge_obs.indels, parent, node, alphabet),
      endpoints: Some((parent_key, key)),
      insertion_changes,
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
  alphabet: &Alphabet,
  composition: &CompositionIndex,
  parent: GraphNodeKey,
) -> Result<LogLh, Report> {
  if child_no_data.is_empty() {
    return Ok(LogLh::ZERO);
  }
  let log_total = |dis: &[f64]| izip!(dis, pi).map(|(&value, &p)| value * p).sum::<f64>().ln();
  let mut log_lh = LogLh::ZERO;
  let mut listed = Vec::new();
  for &(start, end) in child_no_data {
    for (pos, site) in msg_to_child.variable.profiles_in_range(start, end) {
      listed.push(pos);
      log_lh += LogLh::new(log_total(site.dis));
    }
  }
  let (default_ranges, table_ranges) = msg_to_child.shared.ranged.partition_domain(child_no_data);
  let mut add_piece = |ranges: &[(usize, usize)], profiles: &SharedProfiles| -> Result<(), Report> {
    if ranges.is_empty() {
      return Ok(());
    }
    let counts = composition.count_ranges_clamped(parent, CompositionMode::Ancestral, ranges, &listed)?;
    for (state, count) in alphabet.canonical().zip(counts) {
      if count > 0
        && let Some(shared) = profiles.get(state)
      {
        log_lh += LogLh::new(count.to_f64_exact() * log_total(&shared.dis));
      }
    }
    Ok(())
  };
  add_piece(&default_ranges, &msg_to_child.shared.default)?;
  for (id, ranges) in &table_ranges {
    add_piece(ranges, msg_to_child.shared.ranged.profile(*id))?;
  }
  Ok(log_lh)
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
