use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::partition::marginal::shared::update::{
  MarginalBackward, MarginalEdges, MarginalForward, MarginalPasses, MarginalUpdate,
};
use crate::partition::marginal::sparse::counts::FitchCounts;
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::{backward, forward};
use crate::partition::storage::sparse::{
  SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState,
};
use crate::seq::mutation::{Mutation, MutationTrack, Sub, combine_edge_mutations};
use crate::{make_error, make_internal_report};
use eyre::Report;
use itertools::Itertools;
use std::collections::BTreeSet;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::reroot::EdgeMergeInfo;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::Seq;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection_iter;
use treetime_utils::interval::range_union::range_union;

#[derive(Clone, Debug)]
pub struct PartitionMarginalSparse {
  pub alphabet: Alphabet,
  pub length: usize,
  pub total_length: usize,
  pub root_sequence: Seq,
  pub obs_nodes: NodeMap<SparseNodeObs>,
  pub obs_edges: EdgeMap<SparseEdgeObs>,
  pub inheritance: Inheritance,
}

impl PartitionMarginalSparse {
  #[must_use]
  pub(crate) fn with_total_length(self, total_length: usize) -> Self {
    Self { total_length, ..self }
  }

  pub(crate) fn edge_subs(&self, estimates: &EdgeMap<Vec<Sub>>, edge_key: GraphEdgeKey) -> Result<Vec<Sub>, Report> {
    match estimates.get(edge_key) {
      Some(subs) => Ok(subs.clone()),
      None => make_error!("edge_subs() called before marginal inference populated subs_ml for edge {edge_key:?}"),
    }
  }

  pub fn edge_fitch_mutations(&self, edge_key: GraphEdgeKey, track: &MutationTrack) -> Result<Vec<Mutation>, Report> {
    let edge = &self.obs_edges[&edge_key];
    combine_edge_mutations(edge.fitch_subs().to_vec(), &edge.indels, track)
  }

  pub(crate) fn edge_indels(&self, edge_key: GraphEdgeKey) -> Vec<crate::seq::indel::InDel> {
    self.obs_edges[&edge_key].indels.clone()
  }

  pub fn fitch_root_sequence(&self) -> Seq {
    self.root_sequence.clone()
  }

  pub(crate) fn edge_effective_length(&self, graph: &Graph, edge_key: GraphEdgeKey) -> Result<usize, Report> {
    let (parent_key, child_key) = graph.edge_endpoints(edge_key)?;
    let parent_non_char = &self.obs_nodes[&parent_key].ranges.non_char;
    let child_non_char = &self.obs_nodes[&child_key].ranges.non_char;

    let non_char_positions: usize = range_union(&[parent_non_char.clone(), child_non_char.clone()])
      .iter()
      .map(|(start, end)| end - start)
      .sum();

    Ok(self.length.saturating_sub(non_char_positions))
  }

  /// A resolved gap cuts off evidence from any insertion below it. For the
  /// remaining sites only the direct children's coverage matters.
  pub(crate) fn unknown_from_children(
    &self,
    children: impl Iterator<Item = GraphNodeKey>,
    gaps: &[(usize, usize)],
  ) -> Result<Vec<(usize, usize)>, Report> {
    let non_chars = children.map(|key| {
      self
        .obs_nodes
        .get(key)
        .map(|obs| &obs.ranges.non_char)
        .ok_or_else(|| make_internal_report!("Child {key} has no sequence observation"))
    });
    let ranges = non_chars.collect::<Result<Vec<_>, _>>()?;
    let without_data = range_intersection_iter(ranges.into_iter()).collect_vec();
    Ok(range_difference(&without_data, gaps))
  }

  /// Return whether the parent's view of this node changed. Topology edits
  /// update adjacency before rebuilding the schedule, so read live edges.
  pub(crate) fn refresh_unknown(&mut self, graph: &Graph, key: GraphNodeKey) -> Result<bool, Report> {
    let node = graph
      .get_node(key)
      .ok_or_else(|| make_internal_report!("Node {key} not found"))?;
    let mut children = graph
      .children_keys_of(node)
      .filter(|&(_, edge)| self.inheritance.carries(edge))
      .map(|(child, _)| child)
      .peekable();
    if children.peek().is_none() {
      return Ok(false);
    }
    let missing = || make_internal_report!("Node {key} has no sequence observation");
    let gaps = &self.obs_nodes.get(key).ok_or_else(missing)?.ranges.gaps;
    let unknown = self.unknown_from_children(children, gaps)?;
    let obs = self.obs_nodes.get_mut(key).ok_or_else(missing)?;
    Ok(obs.ranges.set_unknown(unknown))
  }

  /// Stop as soon as the next ancestor would see exactly the same coverage.
  pub(crate) fn refresh_unknown_upwards(&mut self, graph: &Graph, mut key: GraphNodeKey) -> Result<(), Report> {
    while self.refresh_unknown(graph, key)? {
      let node = graph
        .get_node(key)
        .ok_or_else(|| make_internal_report!("Node {key} not found"))?;
      let parent = node
        .inbound()
        .iter()
        .copied()
        .filter(|&edge| self.inheritance.carries(edge))
        .at_most_one()
        .map_err(|mut edges| {
          make_internal_report!(
            "Node {key} has multiple parent edges in one partition: {}",
            edges.join(", ")
          )
        })?;
      let Some(edge) = parent else { break };
      key = graph.get_source_node_key(edge)?;
    }
    Ok(())
  }

  pub(crate) fn edge_indel_count(&self, edge_key: GraphEdgeKey) -> usize {
    self.obs_edges[&edge_key].indels.len()
  }

  pub(crate) fn reconcile_topology(&mut self, graph: &Graph, merges: &[EdgeMergeInfo]) -> Result<(), Report> {
    let merged_from: EdgeMap<GraphNodeKey> = merges
      .iter()
      .map(|merge| (merge.merged_edge_key, merge.removed_node_key))
      .collect();
    let new_nodes: Vec<(GraphNodeKey, GraphNodeKey)> = graph
      .get_nodes()
      .map(|node| node.key())
      .filter(|key| !self.obs_nodes.contains_key(key))
      .map(|key| Ok((key, self.sequence_source(graph, &merged_from, key)?)))
      .collect::<Result<_, Report>>()?;
    for (key, source) in new_nodes {
      let obs = self.obs_nodes[&source].clone();
      self.obs_nodes.insert(key, obs);
    }

    let graph_node_keys: BTreeSet<GraphNodeKey> = graph.get_nodes().map(|n| n.key()).collect();
    let graph_edge_keys: BTreeSet<GraphEdgeKey> = graph.get_edges().map(|e| e.key()).collect();
    for &key in &graph_edge_keys {
      self.obs_edges.entry(key).or_default();
    }
    self.obs_nodes.retain(|k, _| graph_node_keys.contains(&k));
    self.obs_edges.retain(|k, _| graph_edge_keys.contains(&k));
    Ok(())
  }

  fn sequence_source(
    &self,
    graph: &Graph,
    merged_from: &EdgeMap<GraphNodeKey>,
    node_key: GraphNodeKey,
  ) -> Result<GraphNodeKey, Report> {
    let mut key = node_key;
    while let Some((parent_key, edge_key)) = graph.node_parent(key)? {
      if let Some(&removed_key) = merged_from.get(edge_key) {
        return Ok(removed_key);
      }
      if self.obs_nodes.contains_key(parent_key) {
        return Ok(parent_key);
      }
      key = parent_key;
    }
    Err(make_internal_report!(
      "Node {node_key} is new after a topology change, but no ancestor carries a sequence observation"
    ))
  }

  pub(in crate::partition::marginal) fn update_with_counts(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
    counts: &mut Option<Arc<FitchCounts>>,
  ) -> Result<MarginalUpdate<SparseNodeState, SparseEdgeBackward, SparseEdgeForward, Vec<Sub>>, Report> {
    let passes = SparsePasses::new(self, gtr, graph, branch_lengths, cancel, counts.take())?;
    let MarginalBackward { node_states, backward } = backward::run(&passes)?;
    let log_lh = self
      .inheritance
      .roots(&passes.schedule)
      .map(|root| self.get_log_lh(&node_states, root))
      .sum();
    let forward = forward::run(&passes, node_states, &backward)?;
    *counts = Some(passes.counts);
    Ok(MarginalUpdate::new(log_lh, backward, forward))
  }
}

pub(super) struct SparsePasses<'a> {
  pub(super) partition: &'a PartitionMarginalSparse,
  pub(super) schedule: GraphSchedule<'a>,
  pub(super) counts: Arc<FitchCounts>,
  pub(super) states: PathStates<'a>,
  pub(super) gtr: &'a GTR,
  pub(super) branch_lengths: &'a EdgeMap<f64>,
  pub(super) cancel: &'a dyn Cancel,
}

impl<'a> SparsePasses<'a> {
  fn new(
    partition: &'a PartitionMarginalSparse,
    gtr: &'a GTR,
    graph: &'a Graph,
    branch_lengths: &'a EdgeMap<f64>,
    cancel: &'a dyn Cancel,
    previous: Option<Arc<FitchCounts>>,
  ) -> Result<Self, Report> {
    cancel.check()?;
    let schedule = GraphSchedule::new(graph)?;
    partition.inheritance.require_one_parent(&schedule)?;
    let states = PathStates::new(partition, &schedule)?;
    let counts = FitchCounts::prepare(partition, &schedule, &states, previous, cancel)?;
    Ok(Self {
      partition,
      schedule,
      counts,
      states,
      gtr,
      branch_lengths,
      cancel,
    })
  }
}

impl MarginalPasses for PartitionMarginalSparse {
  fn inheritance(&self) -> &Inheritance {
    &self.inheritance
  }

  type Node = SparseNodeState;
  type Backward = SparseEdgeBackward;
  type Forward = SparseEdgeForward;
  type Estimate = Vec<Sub>;

  fn marginal_backward(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<MarginalBackward<SparseNodeState, SparseEdgeBackward>, Report> {
    backward::run(&SparsePasses::new(self, gtr, graph, branch_lengths, cancel, None)?)
  }

  fn marginal_forward(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    node_states: NodeMap<SparseNodeState>,
    backward: &EdgeMap<SparseEdgeBackward>,
    cancel: &dyn Cancel,
  ) -> Result<MarginalForward<SparseNodeState, SparseEdgeForward, Vec<Sub>>, Report> {
    forward::run(
      &SparsePasses::new(self, gtr, graph, branch_lengths, cancel, None)?,
      node_states,
      backward,
    )
  }

  fn marginal_update(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<MarginalUpdate<Self::Node, Self::Backward, Self::Forward, Self::Estimate>, Report> {
    self.update_with_counts(gtr, graph, branch_lengths, cancel, &mut None)
  }
}

pub type SparseMarginalEdges = MarginalEdges<SparseEdgeBackward, SparseEdgeForward, Vec<Sub>>;
