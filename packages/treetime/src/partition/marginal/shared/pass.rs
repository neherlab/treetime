use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::MutationCounts;
use crate::partition::marginal::dense::partition::assign_sequence;
use crate::partition::marginal::shared::data::{DenseInputs, count_transitions_dense};
use crate::partition::marginal::shared::normalize::{
  divide_out, forward_log_lh_add_normalization, forward_log_lh_remove_child, normalize_inplace,
  normalize_sites_from_log, normalize_sites_inplace,
};
use crate::partition::marginal::shared::update::{MarginalBackward, MarginalForward, MarginalPasses, TransitionCounts};
use crate::partition::storage::dense::{
  DenseEdgeBackward, DenseEdgeEstimate, DenseEdgeForward, DenseLeafObs, DenseNodeState, DenseSeqDistribution,
  DenseSeqInfo,
};
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::seq::indel::{InDel, compute_node_ranges, indels_between, resolve_gaps, resolve_indels_backward};
use eyre::Report;
use itertools::Itertools;
use ndarray::Array2;
use smallvec::smallvec;
use std::sync::Arc;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::schedule_scan::{NodeEdgeMaps, PerEdge};
use treetime_graph::scope::Inheritance;
use treetime_primitives::LogLh;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;
use treetime_utils::{make_internal_error, make_internal_report};

impl<P: IndexedPartition> MarginalPasses for P {
  type Node = DenseNodeState;
  type Backward = DenseEdgeBackward;
  type Forward = DenseEdgeForward;
  type Estimate = DenseEdgeEstimate;

  fn inheritance(&self) -> &Inheritance {
    &self.inputs().inheritance
  }

  fn marginal_backward(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<MarginalBackward<DenseNodeState, DenseEdgeBackward>, Report> {
    let kind = self.indexed_kind();
    indexed_backward(self.inputs(), gtr, kind, graph, branch_lengths, cancel)
  }

  fn marginal_forward(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    node_states: NodeMap<DenseNodeState>,
    backward: &EdgeMap<DenseEdgeBackward>,
    cancel: &dyn Cancel,
  ) -> Result<MarginalForward<DenseNodeState, DenseEdgeForward, DenseEdgeEstimate>, Report> {
    let kind = self.indexed_kind();
    indexed_forward(
      self.inputs(),
      gtr,
      kind,
      graph,
      branch_lengths,
      node_states,
      backward,
      cancel,
    )
  }
}

impl<P: IndexedPartition> TransitionCounts for P {
  fn count_transitions(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    node_states: &NodeMap<DenseNodeState>,
    backward: &EdgeMap<DenseEdgeBackward>,
    forward: &EdgeMap<DenseEdgeForward>,
  ) -> Result<MutationCounts, Report> {
    count_transitions_dense(
      self.inputs(),
      gtr,
      graph,
      branch_lengths,
      node_states,
      backward,
      forward,
    )
  }
}

pub(crate) fn indexed_backward(
  inputs: &DenseInputs,
  gtr: &GTR,
  kind: IndexedKind<'_>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
) -> Result<MarginalBackward<DenseNodeState, DenseEdgeBackward>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = &inputs.inheritance;
  inheritance.require_one_parent(&schedule)?;
  let pass = IndexedBackwardPass {
    schedule: &schedule,
    gtr,
    min_branch_length: inputs.min_branch_length,
    branch_lengths,
    inheritance,
    cancel,
  };
  let mut history = match kind {
    IndexedKind::Dense { leaves, length, .. } => pass.resolve_history(leaves, length)?,
    IndexedKind::Discrete { .. } => NodeMap::new(),
  };
  let nodes = schedule.preorder().iter().map(|&key| (key, history.remove(key)));
  let outputs = schedule.scan_up(nodes, |key, seq, children| pass.node(key, kind, seq, &children))?;
  let NodeEdgeMaps { nodes, edges } = inheritance.split_parent_edge(&schedule, outputs.unwrap_present().into_map()?)?;
  Ok(MarginalBackward {
    node_states: nodes,
    backward: edges,
  })
}

struct IndexedBackwardPass<'a> {
  schedule: &'a GraphSchedule<'a>,
  gtr: &'a GTR,
  min_branch_length: f64,
  branch_lengths: &'a EdgeMap<f64>,
  inheritance: &'a Inheritance,
  cancel: &'a dyn Cancel,
}

impl IndexedBackwardPass<'_> {
  fn resolve_history(&self, leaves: &NodeMap<DenseLeafObs>, length: usize) -> Result<NodeMap<DenseSeqInfo>, Report> {
    let mut nodes = NodeMap::new();
    for &key in self.schedule.postorder() {
      self.cancel.check()?;
      if !self.inheritance.holds(self.schedule, key) {
        continue;
      }
      let children = self
        .inheritance
        .children(self.schedule, key)
        .map(|(_, child, _)| &nodes[&child])
        .collect_vec();
      let seq = if children.is_empty() {
        leaves
          .get(key)
          .ok_or_else(|| make_internal_report!("Leaf {key} has no observation"))?
          .seq_info()
      } else {
        backward_internal_dense(&children, length)
      };
      nodes.insert(key, seq);
    }
    for &key in self.schedule.preorder() {
      let Some(mut seq) = nodes.remove(key) else { continue };
      if let Some((_, parent, _)) = self.inheritance.parent(self.schedule, key) {
        let parent = &nodes[&parent];
        let gaps = resolve_gaps(
          &seq.variable_indel,
          &seq.ranges.gaps,
          &seq.ranges.non_char,
          &parent.ranges.gaps,
        );
        seq.ranges.set_gaps(gaps);
        seq.origins = range_difference(&parent.ranges.gaps, &seq.ranges.non_char);
      }
      seq.ranges.unknown = range_difference(&seq.ranges.non_char, &seq.ranges.gaps);
      seq.variable_indel.clear();
      nodes.insert(key, seq);
    }
    Ok(nodes)
  }

  fn node(
    &self,
    key: GraphNodeKey,
    kind: IndexedKind<'_>,
    seq: Option<DenseSeqInfo>,
    children: &[IndexedBackwardOutput],
  ) -> Result<(IndexedBackwardOutput, IndexedBackwardOutput), Report> {
    self.cancel.check()?;
    if !self.inheritance.holds(self.schedule, key) {
      return Ok((None, None));
    }
    let carried = self
      .inheritance
      .child_messages(self.schedule, key, children)?
      .into_iter()
      .map(|(_, _, child)| child.as_ref())
      .collect_vec();
    let (mut node, msg_to_parent) = if carried.is_empty() {
      match kind {
        IndexedKind::Dense { alphabet, .. } => {
          let seq = seq.ok_or_else(|| make_internal_report!("Missing indel history at {key}"))?;
          let dis = alphabet.seq2prof(&seq.sequence)?;
          (
            DenseNodeState {
              seq,
              profile: DenseSeqDistribution::default(),
            },
            DenseSeqDistribution::new(dis, LogLh::ZERO),
          )
        },
        IndexedKind::Discrete { leaves } => discrete_leaf_backward(
          leaves
            .get(key)
            .ok_or_else(|| make_internal_report!("Leaf {key} has no observation"))?,
        ),
      }
    } else {
      let seq = seq.unwrap_or_else(|| DenseSeqInfo {
        ranges: ObservationRanges::new(
          treetime_utils::interval::range_intersection::range_intersection_iter(
            carried.iter().map(|child| &child.0.seq.ranges.non_char),
          )
          .collect(),
          vec![],
        ),
        ..DenseSeqInfo::default()
      });
      let child_edges = carried
        .iter()
        .map(|child| {
          child.1.first().ok_or_else(|| {
            make_internal_report!("A backward child of node {key} published no message for its parent edge")
          })
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let Some((first_edge, other_edges)) = child_edges.split_first() else {
        return make_internal_error!("Internal node {key} has no children");
      };
      let mut log_dis = first_edge.msg_from_child.dis.mapv(f64::ln);
      for edge in other_edges {
        log_dis.zip_mut_with(&edge.msg_from_child.dis, |l, &p| *l += p.ln());
      }
      let (dis, site_log_norms) = normalize_sites_from_log(log_dis);
      let delta_ll = site_log_norms.iter().sum();
      let log_lh = child_edges.iter().map(|edge| edge.msg_from_child.log_lh).sum::<LogLh>() + LogLh::new(delta_ll);
      let profile = DenseSeqDistribution { dis, log_lh };
      (
        DenseNodeState {
          seq,
          profile: profile.clone(),
        },
        profile,
      )
    };

    let parent_message = if let Some((_, _, edge_key)) = self.inheritance.parent(self.schedule, key) {
      let branch_length = self.branch_lengths[&edge_key].max(self.min_branch_length);
      let mut dis = self.gtr.propagate_profile(&msg_to_parent.dis, branch_length, false);
      // Each insertion contributes its component likelihood, independent of the parent state.
      for &(start, end) in &node.seq.origins {
        for pos in start..end {
          dis.row_mut(pos).fill(msg_to_parent.dis.row(pos).dot(self.gtr.pi()));
        }
      }
      smallvec![DenseEdgeBackward {
        excluded: range_union(&[node.seq.ranges.non_char.clone(), node.seq.origins.clone()]),
        msg_from_child: DenseSeqDistribution {
          dis,
          log_lh: msg_to_parent.log_lh,
        },
        msg_to_parent,
      }]
    } else {
      node.seq.origins = range_difference(&[(0, msg_to_parent.dis.nrows())], &node.seq.ranges.non_char);
      let mut dis = &msg_to_parent.dis * self.gtr.pi();
      let root_log_norms = normalize_sites_inplace(&mut dis);
      let delta_ll = root_log_norms.iter().sum();
      node.profile = DenseSeqDistribution {
        dis,
        log_lh: msg_to_parent.log_lh + LogLh::new(delta_ll),
      };
      PerEdge::new()
    };

    let output = Arc::new((node, parent_message));
    Ok((Some(Arc::clone(&output)), Some(output)))
  }
}

type IndexedBackwardOutput = Option<Arc<(DenseNodeState, PerEdge<DenseEdgeBackward>)>>;

fn discrete_leaf_backward(obs: &Array2<f64>) -> (DenseNodeState, DenseSeqDistribution) {
  let profile = DenseSeqDistribution::new(obs.clone(), LogLh::ZERO);
  let node = DenseNodeState {
    seq: DenseSeqInfo {
      ranges: ObservationRanges::new(
        if obs.ncols() > 1 && obs.iter().all(|&v| v.to_bits() == 1.0_f64.to_bits()) {
          vec![(0, 1)]
        } else {
          vec![]
        },
        vec![],
      ),
      ..DenseSeqInfo::default()
    },
    profile: profile.clone(),
  };
  (node, profile)
}

fn backward_internal_dense(children: &[&DenseSeqInfo], length: usize) -> DenseSeqInfo {
  let child_non_chars = children.iter().map(|child| &child.ranges.non_char).collect_vec();
  let child_gaps = children.iter().map(|child| &child.ranges.gaps).collect_vec();
  let ranges = compute_node_ranges(&child_non_chars, &child_gaps);
  let child_unknown = children.iter().map(|child| &child.ranges.unknown).collect_vec();
  let child_variable_indels = children.iter().map(|child| &child.variable_indel).collect_vec();
  let indels = resolve_indels_backward(&child_gaps, &child_unknown, &child_variable_indels, length);
  DenseSeqInfo {
    ranges: ObservationRanges::new(ranges.unknown, indels.resolved_gaps),
    variable_indel: indels.variable_indel,
    ..DenseSeqInfo::default()
  }
}

#[expect(
  clippy::too_many_arguments,
  reason = "the pass takes its partition inputs, model and kind, its data (graph, branch lengths, node states, backward messages) and the cancellation sink as separate values; no type holds them together"
)]
pub(crate) fn indexed_forward(
  inputs: &DenseInputs,
  gtr: &GTR,
  kind: IndexedKind<'_>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  node_states: NodeMap<DenseNodeState>,
  backward: &EdgeMap<DenseEdgeBackward>,
  cancel: &dyn Cancel,
) -> Result<MarginalForward<DenseNodeState, DenseEdgeForward, DenseEdgeEstimate>, Report> {
  let IndexedForwardMessages { node_states, forward } =
    indexed_forward_messages(inputs, gtr, graph, branch_lengths, node_states, backward, cancel)?;
  let (node_states, estimates) = indexed_forward_sequences(inputs, kind, graph, node_states, cancel)?;
  Ok(MarginalForward {
    node_states,
    forward,
    estimates,
  })
}

pub(crate) fn indexed_forward_messages(
  inputs: &DenseInputs,
  gtr: &GTR,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  node_states: NodeMap<DenseNodeState>,
  backward: &EdgeMap<DenseEdgeBackward>,
  cancel: &dyn Cancel,
) -> Result<IndexedForwardMessages, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = &inputs.inheritance;
  inheritance.require_one_parent(&schedule)?;
  let pass = IndexedForwardPass {
    schedule: &schedule,
    gtr,
    min_branch_length: inputs.min_branch_length,
    branch_lengths,
    inheritance,
    cancel,
  };
  let outputs = schedule.scan_down(
    inheritance.join_parent_edge(&schedule, node_states, backward.iter().collect()),
    |key, (node, backward), parents: PerEdge<Option<IndexedForwardOutput>>| {
      let Some(node) = node else {
        return Ok((None, None));
      };
      let parent = inheritance.parent_message(&schedule, key, &parents)?;
      let (output, message) = pass.node(key, node, backward, parent.map(|(_, _, parent)| &parent.0))?;
      Ok((Some(output), Some(message)))
    },
  )?;
  let NodeEdgeMaps { nodes, edges } = inheritance.split_parent_edge(&schedule, outputs.unwrap_present().into_map()?)?;
  Ok(IndexedForwardMessages {
    node_states: nodes,
    forward: edges,
  })
}

pub(crate) struct IndexedForwardMessages {
  pub(crate) node_states: NodeMap<DenseNodeState>,
  pub(crate) forward: EdgeMap<DenseEdgeForward>,
}

pub(crate) fn indexed_forward_sequences(
  inputs: &DenseInputs,
  kind: IndexedKind<'_>,
  graph: &Graph,
  node_states: NodeMap<DenseNodeState>,
  cancel: &dyn Cancel,
) -> Result<(NodeMap<DenseNodeState>, EdgeMap<DenseEdgeEstimate>), Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = &inputs.inheritance;
  inheritance.require_one_parent(&schedule)?;
  let mut node_states = node_states;
  let node_inputs = schedule
    .preorder()
    .iter()
    .map(|&key| (key, node_states.remove(key)))
    .collect_vec();
  let outputs = schedule.scan_down(
    node_inputs,
    |key, node: Option<DenseNodeState>, parents: PerEdge<Option<IndexedSequenceOutput>>| {
      cancel.check()?;
      let Some(mut node) = node else {
        return Ok((None, None));
      };
      let parent = inheritance
        .parent_message(&schedule, key, &parents)?
        .map(|(_, _, parent)| &parent.0);
      let indels = match kind {
        IndexedKind::Dense { alphabet, .. } => {
          let is_leaf = inheritance.children(&schedule, key).next().is_none();
          forward_post_dense(is_leaf, parent, &mut node, alphabet)
        },
        IndexedKind::Discrete { .. } => vec![],
      };
      let edges = parent.map(|_| DenseEdgeEstimate { indels }).into_iter().collect();
      let output = Arc::new((node, edges));
      Ok((Some(Arc::clone(&output)), Some(output)))
    },
  )?;
  let NodeEdgeMaps { nodes, edges } = inheritance.split_parent_edge(&schedule, outputs.unwrap_present().into_map()?)?;
  Ok((nodes, edges))
}

type IndexedSequenceOutput = Arc<(DenseNodeState, PerEdge<DenseEdgeEstimate>)>;

struct IndexedForwardPass<'a> {
  schedule: &'a GraphSchedule<'a>,
  gtr: &'a GTR,
  min_branch_length: f64,
  branch_lengths: &'a EdgeMap<f64>,
  inheritance: &'a Inheritance,
  cancel: &'a dyn Cancel,
}

impl IndexedForwardPass<'_> {
  fn node(
    &self,
    key: GraphNodeKey,
    mut node: DenseNodeState,
    backward: Option<&DenseEdgeBackward>,
    parent: Option<&DenseNodeState>,
  ) -> Result<(IndexedForwardOutput, IndexedForwardOutput), Report> {
    self.cancel.check()?;
    let msg_to_child = match (self.inheritance.parent(self.schedule, key), backward, parent) {
      (Some((_, _, edge_key)), Some(backward), Some(parent)) => {
        let mut dis = divide_out(&parent.profile.dis, &backward.msg_from_child.dis);
        let delta_ll = normalize_inplace(&mut dis);
        let log_lh = forward_log_lh_remove_child(parent.profile.log_lh, backward.msg_from_child.log_lh);
        let log_lh = forward_log_lh_add_normalization(log_lh, delta_ll);
        let mut msg_to_child = DenseSeqDistribution { dis, log_lh };
        let branch_length = self.branch_lengths[&edge_key].max(self.min_branch_length);
        let mut msg_child = self.gtr.evolve(&msg_to_child.dis, branch_length, false);
        for &(start, end) in &node.seq.origins {
          for pos in start..end {
            msg_to_child.dis.row_mut(pos).assign(self.gtr.pi());
            msg_child.row_mut(pos).assign(self.gtr.pi());
          }
        }
        let mut dis = &backward.msg_to_parent.dis * &msg_child;
        let delta_ll = normalize_inplace(&mut dis);
        node.profile = DenseSeqDistribution {
          dis,
          log_lh: backward.msg_to_parent.log_lh + msg_to_child.log_lh + LogLh::new(delta_ll),
        };
        Some(msg_to_child)
      },
      (None, None, None) => None,
      _ => {
        return Err(make_internal_report!(
          "Marginal forward pass received an inconsistent parent edge and parent message at node {key}"
        ));
      },
    };

    let edges = msg_to_child
      .map(|msg_to_child| DenseEdgeForward { msg_to_child })
      .into_iter()
      .collect();
    let output = Arc::new((node, edges));
    Ok((Arc::clone(&output), output))
  }
}

type IndexedForwardOutput = Arc<(DenseNodeState, PerEdge<DenseEdgeForward>)>;

fn forward_post_dense(
  is_leaf: bool,
  parent: Option<&DenseNodeState>,
  node: &mut DenseNodeState,
  alphabet: &Alphabet,
) -> Vec<InDel> {
  if !is_leaf {
    node.seq.sequence = assign_sequence(node, alphabet, parent.map(|p| &p.seq.sequence));
  }
  parent.map_or_else(Vec::new, |parent| {
    indels_between(
      &parent.seq.ranges.gaps,
      &node.seq.ranges.gaps,
      &parent.seq.sequence,
      &node.seq.sequence,
    )
  })
}

pub(crate) trait IndexedPartition {
  fn inputs(&self) -> &DenseInputs;

  fn indexed_kind(&self) -> IndexedKind<'_>;
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum IndexedKind<'a> {
  Dense {
    alphabet: &'a Alphabet,
    length: usize,
    leaves: &'a NodeMap<DenseLeafObs>,
  },
  Discrete {
    leaves: &'a NodeMap<Array2<f64>>,
  },
}
