use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::partition::marginal::shared::update::{MarginalBackward, MarginalEdges, MarginalForward, MarginalPasses};
use crate::partition::marginal::sparse::{backward, forward};
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::storage::composition_index::{CompositionIndex, topology_fingerprint};
use crate::partition::storage::sparse::{
  SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState,
};
use crate::seq::mutation::{Mutation, MutationTrack, Sub, combine_edge_mutations};
use crate::{make_error, make_internal_report};
use eyre::Report;
use itertools::izip;
use parking_lot::RwLock;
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
use treetime_utils::interval::range_union::range_union;

/// When a site's profile counts as equal to the shared profile of its group and needs no entry of its own.
#[derive(Clone, Copy, Debug)]
pub struct FoldTolerance {
  pub log_relative: f64,
  pub absolute: f64,
}

impl FoldTolerance {
  #[cfg(test)]
  pub(crate) const EXACT: Self = Self {
    log_relative: 0.0,
    absolute: 0.0,
  };

  pub(crate) fn is_close(self, candidate: &[f64], shared: &[f64]) -> bool {
    izip!(candidate, shared).all(|(&a, &b)| {
      if a == 0.0 || b == 0.0 {
        a == 0.0 && b == 0.0
      } else {
        (a - b).abs() <= self.absolute
      }
    })
  }

  pub(crate) fn is_close_log(self, candidate: &[f64], shared: &[f64]) -> bool {
    izip!(candidate, shared).all(|(&a, &b)| {
      (a == f64::NEG_INFINITY && b == f64::NEG_INFINITY)
        || ((a.exp() - b.exp()).abs() <= self.absolute && (a - b).abs() <= self.log_relative)
    })
  }
}

impl Default for FoldTolerance {
  fn default() -> Self {
    Self {
      log_relative: 1e-3,
      absolute: 1e-8,
    }
  }
}

#[derive(Default)]
struct CompositionCache(RwLock<Option<Arc<CompositionIndex>>>);

impl CompositionCache {
  fn clear(&mut self) {
    *self.0.get_mut() = None;
  }

  fn get_matching(&self, fingerprint: u64) -> Option<Arc<CompositionIndex>> {
    let guard = self.0.read();
    guard
      .as_ref()
      .filter(|index| index.topology_fingerprint() == fingerprint)
      .map(Arc::clone)
  }

  fn set(&self, index: Arc<CompositionIndex>) {
    *self.0.write() = Some(index);
  }
}

impl Clone for CompositionCache {
  fn clone(&self) -> Self {
    Self(RwLock::new(self.0.read().as_ref().map(Arc::clone)))
  }
}

impl std::fmt::Debug for CompositionCache {
  fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
    f.debug_struct("CompositionCache")
      .field("cached", &self.0.read().is_some())
      .finish()
  }
}

#[derive(Clone, Debug)]
#[expect(
  clippy::partial_pub_fields,
  reason = "sequence history fields are encapsulated so mutations invalidate the cached composition index"
)]
pub struct PartitionMarginalSparse {
  pub alphabet: Alphabet,
  pub length: usize,
  pub total_length: usize,
  pub fold: FoldTolerance,
  root_sequence: Seq,
  obs_nodes: NodeMap<SparseNodeObs>,
  obs_edges: EdgeMap<SparseEdgeObs>,
  inheritance: Inheritance,
  composition: CompositionCache,
}

impl PartitionMarginalSparse {
  pub(crate) fn new(
    alphabet: Alphabet,
    length: usize,
    root_sequence: Seq,
    obs_nodes: NodeMap<SparseNodeObs>,
    obs_edges: EdgeMap<SparseEdgeObs>,
    inheritance: Inheritance,
  ) -> Self {
    Self {
      alphabet,
      length,
      total_length: length,
      fold: FoldTolerance::default(),
      root_sequence,
      obs_nodes,
      obs_edges,
      inheritance,
      composition: CompositionCache::default(),
    }
  }

  #[must_use]
  pub(crate) fn with_total_length(self, total_length: usize) -> Self {
    Self { total_length, ..self }
  }

  pub(crate) fn root_sequence(&self) -> &Seq {
    &self.root_sequence
  }

  pub(crate) fn obs_nodes(&self) -> &NodeMap<SparseNodeObs> {
    &self.obs_nodes
  }

  pub(crate) fn obs_edges(&self) -> &EdgeMap<SparseEdgeObs> {
    &self.obs_edges
  }

  #[expect(
    clippy::same_name_method,
    reason = "inherent accessor matches MarginalPasses::inheritance so callers need not import the trait"
  )]
  pub(crate) fn inheritance(&self) -> &Inheritance {
    &self.inheritance
  }

  pub(crate) fn invalidate_composition(&mut self) {
    self.composition.clear();
  }

  pub(crate) fn root_sequence_mut(&mut self) -> &mut Seq {
    self.invalidate_composition();
    &mut self.root_sequence
  }

  pub(crate) fn obs_nodes_mut(&mut self) -> &mut NodeMap<SparseNodeObs> {
    self.invalidate_composition();
    &mut self.obs_nodes
  }

  pub(crate) fn obs_edges_mut(&mut self) -> &mut EdgeMap<SparseEdgeObs> {
    self.invalidate_composition();
    &mut self.obs_edges
  }

  /// Returns a shared composition index valid for `schedule` (eager `Ancestral` + root `States`/`Reference`),
  /// rebuilding if absent or if the graph topology fingerprint changed.
  pub(crate) fn cached_composition_index(&self) -> Result<Arc<CompositionIndex>, Report> {
    self
      .composition
      .0
      .read()
      .as_ref()
      .map(Arc::clone)
      .ok_or_else(|| make_internal_report!("Composition index is not built for sparse partition"))
  }

  pub(crate) fn composition_index(&self, schedule: &GraphSchedule<'_>) -> Result<Arc<CompositionIndex>, Report> {
    let fp = topology_fingerprint(self, schedule);
    if let Some(cached) = self.composition.get_matching(fp) {
      return Ok(cached);
    }
    let built = Arc::new(CompositionIndex::new_ancestral(self, schedule)?);
    self.composition.set(Arc::clone(&built));
    Ok(built)
  }

  /// Like [`Self::composition_index`], reusing already-extracted `SparseTreeSources` on a cache miss.
  pub(crate) fn composition_index_with_sources(
    &self,
    schedule: &GraphSchedule<'_>,
    sources: &crate::partition::marginal::sparse::path_states::SparseTreeSources,
  ) -> Result<Arc<CompositionIndex>, Report> {
    let fp = topology_fingerprint(self, schedule);
    if let Some(cached) = self.composition.get_matching(fp) {
      return Ok(cached);
    }
    let built = Arc::new(CompositionIndex::new_ancestral_from_sources(
      self,
      &sources.preorder,
      &sources.parents,
      &sources.sources,
      fp,
    )?);
    self.composition.set(Arc::clone(&built));
    Ok(built)
  }

  /// Upgrades the cached composition index when a nonroot `States` or `Reference` query arrives without a
  /// `GraphSchedule`.
  pub(crate) fn cache_composition_index(&self, index: Arc<CompositionIndex>) {
    self.composition.set(index);
  }

  /// Drops any stale index and eagerly builds a fresh composition index for `schedule`.
  pub(crate) fn rebuild_composition(&mut self, schedule: &GraphSchedule<'_>) -> Result<Arc<CompositionIndex>, Report> {
    self.invalidate_composition();
    self.composition_index(schedule)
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

  pub(crate) fn create_edge_contribution(
    &self,
    gtr: &GTR,
    backward: &EdgeMap<SparseEdgeBackward>,
    forward: &EdgeMap<SparseEdgeForward>,
    edge_key: GraphEdgeKey,
  ) -> Result<OptimizationContribution, Report> {
    let composition = self.cached_composition_index()?;
    let fwd = &forward[&edge_key];
    let (parent, child) = fwd
      .endpoints
      .ok_or_else(|| make_internal_report!("Forward edge {edge_key} has no recorded endpoints"))?;
    OptimizationContribution::from_sparse(
      gtr,
      &composition,
      &self.alphabet,
      self.length,
      parent,
      child,
      &backward[&edge_key],
      fwd,
      &self.obs_edges[&edge_key],
    )
  }

  pub(crate) fn edge_indel_count(&self, edge_key: GraphEdgeKey) -> usize {
    self.obs_edges[&edge_key].indels.len()
  }

  pub(crate) fn reconcile_topology(&mut self, graph: &Graph, merges: &[EdgeMergeInfo]) -> Result<(), Report> {
    self.invalidate_composition();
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
    backward::process_backward_indexed(self, gtr, graph, branch_lengths, cancel)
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
