use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::sample::{Resolve, SampleMode};
use crate::partition::marginal::sequences::sample_internal_sequences;
use crate::partition::marginal::shared::update::{MarginalBackward, MarginalEdges, MarginalForward, MarginalPasses};
use crate::partition::marginal::sparse::reconstruct::{
  LeafDowns, internal_ambiguity, leaf_ambiguity, map_seq, map_seq_overlay, map_seq_sampled, reconstruct_leaf_sequence,
};
use crate::partition::marginal::sparse::sequences::fitch_sequence;
use crate::partition::marginal::sparse::{backward, forward};
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::storage::sparse::{
  SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState,
};
use crate::seq::mutation::{Mutation, MutationTrack, Sub, combine_edge_mutations};
use crate::seq::overlay::SeqOverlay;
use crate::seq::sink::AmbiguousSites;
use crate::{make_error, make_internal_report};
use eyre::{Report, WrapErr};
use std::collections::BTreeSet;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::reroot::EdgeMergeInfo;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{LogLh, Seq, seq};
use treetime_utils::interval::range_union::range_union;

#[derive(Clone, Debug)]
pub struct PartitionMarginalSparse {
  pub alphabet: Alphabet,
  pub length: usize,
  pub total_length: usize,
  pub root_sequence: Seq,
  pub obs_nodes: NodeMap<SparseNodeObs>,
  pub obs_edges: EdgeMap<SparseEdgeObs>,
  pub impute_missing_data: bool,
  pub inheritance: Inheritance,
}

impl PartitionMarginalSparse {
  #[must_use]
  pub(crate) fn with_total_length(self, total_length: usize) -> Self {
    Self { total_length, ..self }
  }

  #[must_use]
  pub(crate) fn with_imputation(self, impute_missing_data: bool) -> Self {
    Self {
      impute_missing_data,
      ..self
    }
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

  pub(crate) fn root_sequence(&self, node_states: &NodeMap<SparseNodeState>, graph: &Graph) -> Result<Seq, Report> {
    let schedule = GraphSchedule::new(graph)?;
    let root_key = self.inheritance.root(&schedule)?;
    let sequence = fitch_sequence(self, &schedule, node_states, root_key)?;
    Ok(map_seq(&node_states[&root_key], &sequence, &self.alphabet))
  }

  pub(crate) fn edge_effective_length(&self, graph: &Graph, edge_key: GraphEdgeKey) -> Result<usize, Report> {
    let (parent_key, child_key) = graph.edge_endpoints(edge_key)?;
    let parent_non_char = &self.obs_nodes[&parent_key].non_char;
    let child_non_char = &self.obs_nodes[&child_key].non_char;

    let non_char_positions: usize = range_union(&[parent_non_char.clone(), child_non_char.clone()])
      .iter()
      .map(|(start, end)| end - start)
      .sum();

    Ok(self.length.saturating_sub(non_char_positions))
  }

  pub(crate) fn create_edge_contribution(
    &self,
    gtr: &GTR,
    backward: &EdgeMap<SparseEdgeBackward>,
    forward: &EdgeMap<SparseEdgeForward>,
    edge_key: GraphEdgeKey,
  ) -> Result<OptimizationContribution, Report> {
    OptimizationContribution::from_sparse(
      gtr,
      &backward[&edge_key],
      &forward[&edge_key],
      &self.obs_edges[&edge_key],
    )
  }

  pub(crate) fn edge_indel_count(&self, edge_key: GraphEdgeKey) -> usize {
    self.obs_edges[&edge_key].indels.len()
  }

  pub(crate) fn extract_ancestral_sequence(
    &self,
    graph: &Graph,
    node_states: &NodeMap<SparseNodeState>,
    node_key: GraphNodeKey,
  ) -> Result<SeqOverlay, Report> {
    let Some(node) = node_states.get(node_key) else {
      return Ok(SeqOverlay::from(seq![]));
    };
    let sequence = fitch_sequence(self, &GraphSchedule::new(graph)?, node_states, node_key)?;
    Ok(map_seq_overlay(node, &sequence, &self.alphabet))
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

  pub(crate) fn node_sequence(
    &self,
    graph: &Graph,
    node_states: &NodeMap<SparseNodeState>,
    downs: LeafDowns<'_>,
    impute: bool,
    node_key: GraphNodeKey,
  ) -> Result<Seq, Report> {
    let node_data = &node_states[&node_key];
    let schedule = GraphSchedule::new(graph)?;
    let is_leaf = graph
      .get_node(node_key)
      .ok_or_else(|| make_internal_report!("Node {node_key} not found while reconstructing its sequence"))?
      .is_leaf();
    if !is_leaf {
      let sequence = fitch_sequence(self, &schedule, node_states, node_key)?;
      return Ok(map_seq(node_data, &sequence, &self.alphabet));
    }
    let parent = self
      .inheritance
      .sole_parent(&schedule, node_key)
      .wrap_err_with(|| format!("When reconstructing the sequence of node {node_key}"))?;
    let sequence = fitch_sequence(self, &schedule, node_states, node_key)?;
    let parent_sequence = match (impute, parent) {
      (true, Some((parent_key, _))) => Some(fitch_sequence(self, &schedule, node_states, parent_key)?),
      _ => None,
    };
    let down = parent
      .zip(parent_sequence.as_deref())
      .map(|((parent_key, edge_key), parent_sequence)| downs.down((edge_key, node_key), parent_key, parent_sequence));
    Ok(reconstruct_leaf_sequence(
      &sequence,
      &self.obs_nodes[&node_key],
      down.as_ref(),
      impute,
      &self.alphabet,
    ))
  }

  pub(crate) fn node_ambiguity(
    &self,
    graph: &Graph,
    node_states: &NodeMap<SparseNodeState>,
    downs: LeafDowns<'_>,
    impute: bool,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    let node_data = &node_states[&node_key];
    let schedule = GraphSchedule::new(graph)?;
    let is_leaf = graph
      .get_node(node_key)
      .ok_or_else(|| make_internal_report!("Node {node_key} not found while reporting its ambiguous sites"))?
      .is_leaf();
    if !is_leaf {
      let sequence = fitch_sequence(self, &schedule, node_states, node_key)?;
      return Ok(internal_ambiguity(node_data, &sequence, &self.alphabet, threshold));
    }
    let parent = self
      .inheritance
      .sole_parent(&schedule, node_key)
      .wrap_err_with(|| format!("When reporting the ambiguous sites of node {node_key}"))?;
    let (true, Some((parent_key, edge_key))) = (impute, parent) else {
      return Ok(AmbiguousSites::new());
    };
    let sequence = fitch_sequence(self, &schedule, node_states, node_key)?;
    let parent_sequence = fitch_sequence(self, &schedule, node_states, parent_key)?;
    Ok(leaf_ambiguity(
      &sequence,
      &self.obs_nodes[&node_key],
      &downs.down((edge_key, node_key), parent_key, &parent_sequence),
      &self.alphabet,
      threshold,
    ))
  }

  pub(crate) fn sample_sequences(
    &self,
    graph: &Graph,
    node_states: &NodeMap<SparseNodeState>,
    sample_mode: SampleMode,
    rng: &mut dyn rand::Rng,
  ) -> Result<NodeMap<Seq>, Report> {
    let schedule = GraphSchedule::new(graph)?;
    sample_internal_sequences(graph, &self.inheritance, sample_mode, |key| {
      let sequence = fitch_sequence(self, &schedule, node_states, key)?;
      Ok(map_seq_sampled(
        &node_states[&key],
        &sequence,
        &self.alphabet,
        &mut Resolve::Sample(&mut *rng),
      ))
    })
  }
}

impl MarginalPasses for PartitionMarginalSparse {
  fn inheritance(&self) -> &Inheritance {
    &self.inheritance
  }

  type Node = SparseNodeState;
  type BackwardInput = NodeMap<SparseNodeState>;
  type Backward = SparseEdgeBackward;
  type Forward = SparseEdgeForward;
  type Estimate = Vec<Sub>;

  fn backward_input(node_states: &NodeMap<SparseNodeState>) -> &Self::BackwardInput {
    node_states
  }

  fn fresh_backward_input(node_states: &NodeMap<SparseNodeState>) -> Self::BackwardInput {
    let mut input = node_states.clone();
    for node in input.values_mut() {
      node.profile.log_lh = LogLh::ZERO;
    }
    input
  }

  fn marginal_backward(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    input: &Self::BackwardInput,
    cancel: &dyn Cancel,
  ) -> Result<MarginalBackward<SparseNodeState, SparseEdgeBackward>, Report> {
    backward::process_backward_indexed(self, gtr, graph, branch_lengths, input, cancel)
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
    forward::process_forward_indexed(self, gtr, graph, branch_lengths, node_states, backward, cancel)
  }
}

pub type SparseMarginalEdges = MarginalEdges<SparseEdgeBackward, SparseEdgeForward, Vec<Sub>>;
