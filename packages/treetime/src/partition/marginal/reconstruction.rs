use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::cancel::NoopCancel;
use crate::error::OperationError;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::MutationCounts;
use crate::gtr::refinement::{RateChoice, RateRangeEdge, estimate_gtr_rate, gtr_log_lh};
use crate::partition::marginal::dense::partition::{DenseMarginalEdges, PartitionMarginalDense};
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::sample::SampleMode;
use crate::partition::marginal::shared::reconcile::{live_node_keys, reconcile_node_states};
use crate::partition::marginal::shared::update::{MarginalPasses, MarginalUpdate, TransitionCounts};
use crate::partition::marginal::sparse::mutations::sparse_edge_mutations;
use crate::partition::marginal::sparse::partition::{PartitionMarginalSparse, SparseMarginalEdges};
use crate::partition::marginal::sparse::reconstruct::LeafDowns;
use crate::partition::marginal::sparse::sequences::fitch_node_sequences;
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::resolve::PartitionLayout;
use crate::partition::storage::dense::DenseNodeState;
use crate::partition::storage::sparse::SparseNodeState;
use crate::progress::LogSink;
use crate::seq::indel::InDel;
use crate::seq::mutation::{
  Mutation, MutationTrack, SequenceMutations, Sub, combine_edge_mutations, emit_sequences, stream_sequence_mutations,
};
use crate::seq::overlay::SeqOverlay;
use crate::seq::sink::{AmbiguousSites, SeqStream, SeqTrack};
use eyre::Report;
use rand::Rng;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::reroot::EdgeMergeInfo;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{LogLh, Seq};

#[derive(Clone, Debug)]
pub enum MarginalReconstruction {
  Dense(DenseReconstruction),
  Sparse(SparseReconstruction),
}

macro_rules! each_kind {
  ($self:expr, |$reconstruction:ident| $body:expr) => {
    match $self {
      Self::Dense($reconstruction) => $body,
      Self::Sparse($reconstruction) => $body,
    }
  };
}

impl MarginalReconstruction {
  pub(crate) fn view(&self) -> ReconstructionRef<'_> {
    match self {
      Self::Dense(reconstruction) => ReconstructionRef::Dense(reconstruction),
      Self::Sparse(reconstruction) => ReconstructionRef::Sparse(reconstruction),
    }
  }

  pub(crate) fn gtr(&self) -> &GTR {
    self.view().gtr()
  }

  #[must_use]
  pub(crate) fn with_layout(self, layout: PartitionLayout) -> Self {
    match self {
      Self::Dense(reconstruction) => Self::Dense(reconstruction.with_layout(layout)),
      Self::Sparse(reconstruction) => Self::Sparse(reconstruction.with_layout(layout)),
    }
  }

  #[must_use]
  pub(crate) fn with_total_length(self, total_length: usize) -> Self {
    match self {
      Self::Dense(reconstruction) => Self::Dense(reconstruction.with_total_length(total_length)),
      Self::Sparse(reconstruction) => Self::Sparse(reconstruction.with_total_length(total_length)),
    }
  }

  pub(crate) fn with_estimated_rate(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    range_edge: RateRangeEdge,
    cancel: &dyn Cancel,
    log: &dyn LogSink,
  ) -> Result<(Self, RateChoice), Report> {
    Ok(match self {
      Self::Dense(reconstruction) => {
        let (reconstruction, choice) =
          reconstruction.with_estimated_rate(graph, branch_lengths, range_edge, cancel, log)?;
        (Self::Dense(reconstruction), choice)
      },
      Self::Sparse(reconstruction) => {
        let (reconstruction, choice) =
          reconstruction.with_estimated_rate(graph, branch_lengths, range_edge, cancel, log)?;
        (Self::Sparse(reconstruction), choice)
      },
    })
  }

  pub fn alphabet(&self) -> &Alphabet {
    self.view().alphabet()
  }

  pub(crate) fn graph_log_lh(&self, graph: &Graph) -> Result<LogLh, Report> {
    self.view().graph_log_lh(graph)
  }

  pub(crate) fn sample_sequences(
    &self,
    graph: &Graph,
    sample_mode: SampleMode,
    rng: &mut dyn Rng,
  ) -> Result<NodeMap<Seq>, Report> {
    each_kind!(self, |reconstruction| reconstruction.partition.sample_sequences(
      graph,
      &reconstruction.node_states,
      sample_mode,
      rng
    ))
  }

  pub(crate) fn node_sequence(&self, graph: &Graph, impute: bool, node_key: GraphNodeKey) -> Result<Seq, Report> {
    self.view().node_sequence(graph, impute, node_key)
  }

  pub(crate) fn node_ambiguity(
    &self,
    graph: &Graph,
    impute: bool,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    self.view().node_ambiguity(graph, impute, node_key, threshold)
  }

  pub(crate) fn stream_sequences(
    &self,
    graph: &Graph,
    impute: bool,
    track: SeqTrack<'_>,
    include_leaves: bool,
    report_unknown: bool,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError> {
    self
      .view()
      .stream_sequences(graph, impute, track, include_leaves, report_unknown, sink)
  }

  pub(crate) fn edge_indels(&self, edge_key: GraphEdgeKey) -> Vec<InDel> {
    self.view().edge_indels(edge_key)
  }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum ReconstructionRef<'a> {
  Dense(&'a DenseReconstruction),
  Sparse(&'a SparseReconstruction),
}

impl<'a> ReconstructionRef<'a> {
  pub(crate) fn gtr(self) -> &'a GTR {
    each_kind!(self, |reconstruction| &reconstruction.gtr)
  }

  pub(crate) fn transition_counts(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
  ) -> Result<MutationCounts, Report> {
    each_kind!(self, |reconstruction| reconstruction
      .transition_counts(graph, branch_lengths))
  }

  pub(crate) fn rate_log_lh(
    self,
    mu: f64,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<LogLh, Report> {
    let mut gtr = self.gtr().clone();
    gtr.set_mu(mu)?;
    each_kind!(self, |reconstruction| gtr_log_lh(
      &reconstruction.partition,
      &gtr,
      &reconstruction.node_states,
      graph,
      branch_lengths,
      cancel
    ))
  }

  pub(crate) fn length(self) -> usize {
    each_kind!(self, |reconstruction| reconstruction.partition.length)
  }

  pub(crate) fn layout(self) -> Option<&'a PartitionLayout> {
    each_kind!(self, |reconstruction| reconstruction.layout.as_ref())
  }

  pub(crate) fn alphabet(self) -> &'a Alphabet {
    each_kind!(self, |reconstruction| &reconstruction.partition.alphabet)
  }

  pub(crate) fn inheritance(self) -> &'a Inheritance {
    each_kind!(self, |reconstruction| reconstruction.partition.inheritance())
  }

  pub(crate) fn carries(self, edge_key: GraphEdgeKey) -> bool {
    self.inheritance().carries(edge_key)
  }

  pub(crate) fn graph_log_lh(self, graph: &Graph) -> Result<LogLh, Report> {
    each_kind!(self, |reconstruction| reconstruction
      .partition
      .root_log_lh(graph, &reconstruction.node_states))
  }

  pub(crate) fn node_sequence(self, graph: &Graph, impute: bool, node_key: GraphNodeKey) -> Result<Seq, Report> {
    match self {
      Self::Dense(reconstruction) => {
        reconstruction
          .partition
          .node_sequence(graph, &reconstruction.node_states, impute, node_key)
      },
      Self::Sparse(reconstruction) => reconstruction.partition.node_sequence(
        graph,
        &reconstruction.node_states,
        reconstruction.leaf_downs(),
        impute,
        node_key,
      ),
    }
  }

  pub(crate) fn node_ambiguity(
    self,
    graph: &Graph,
    impute: bool,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    match self {
      Self::Dense(reconstruction) => {
        reconstruction
          .partition
          .node_ambiguity(graph, &reconstruction.node_states, impute, node_key, threshold)
      },
      Self::Sparse(reconstruction) => reconstruction.partition.node_ambiguity(
        graph,
        &reconstruction.node_states,
        reconstruction.leaf_downs(),
        impute,
        node_key,
        threshold,
      ),
    }
  }

  pub(crate) fn stream_sequences(
    self,
    graph: &Graph,
    impute: bool,
    track: SeqTrack<'_>,
    include_leaves: bool,
    report_unknown: bool,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError> {
    let node_sequence = |node_key| self.node_sequence(graph, impute, node_key);
    let node_ambiguity = |node_key, threshold| self.node_ambiguity(graph, impute, node_key, threshold);
    let Self::Sparse(reconstruction) = self else {
      return stream_sequence_mutations(
        graph,
        self.inheritance(),
        self.alphabet(),
        track,
        include_leaves,
        report_unknown,
        node_sequence,
        node_ambiguity,
        |edge_key| self.edge_indels(edge_key),
        sink,
      );
    };
    let inheritance = &reconstruction.partition.inheritance;
    if let Some(sink) = sink {
      emit_sequences(
        graph,
        inheritance,
        track,
        include_leaves,
        node_sequence,
        node_ambiguity,
        sink,
      )?;
    }
    let root_key = GraphSchedule::new(graph)
      .and_then(|schedule| inheritance.root(&schedule))
      .map_err(OperationError::classify)?;
    let root_sequence = node_sequence(root_key).map_err(OperationError::classify)?;
    let edge_mutations = sparse_edge_mutations(
      &reconstruction.partition,
      graph,
      &reconstruction.node_states,
      reconstruction.leaf_downs(),
      impute,
      report_unknown,
      &track.mutation_track(),
    )
    .map_err(OperationError::classify)?;
    Ok(SequenceMutations {
      root_sequence,
      edge_mutations,
    })
  }

  pub(crate) fn extract_ancestral_sequence(self, graph: &Graph, node_key: GraphNodeKey) -> Result<SeqOverlay, Report> {
    match self {
      Self::Dense(reconstruction) => Ok(
        reconstruction
          .partition
          .extract_ancestral_sequence(&reconstruction.node_states, node_key),
      ),
      Self::Sparse(reconstruction) => {
        reconstruction
          .partition
          .extract_ancestral_sequence(graph, &reconstruction.node_states, node_key)
      },
    }
  }

  pub(crate) fn root_sequence(self, graph: &Graph) -> Result<Seq, Report> {
    each_kind!(self, |reconstruction| reconstruction
      .partition
      .root_sequence(&reconstruction.node_states, graph))
  }

  pub(crate) fn edge_subs(self, graph: &Graph, edge_key: GraphEdgeKey) -> Result<Vec<Sub>, Report> {
    match self {
      Self::Dense(reconstruction) => reconstruction
        .partition
        .edge_subs(&reconstruction.node_states, graph, edge_key),
      Self::Sparse(reconstruction) => reconstruction
        .partition
        .edge_subs(&reconstruction.edges.estimates, edge_key),
    }
  }

  pub(crate) fn edge_sub_count(self, graph: &Graph, edge_key: GraphEdgeKey) -> Result<Option<usize>, Report> {
    match self {
      Self::Dense(_) => Ok(Some(self.edge_subs(graph, edge_key)?.len())),
      Self::Sparse(reconstruction) => Ok(reconstruction.edges.estimates.get(edge_key).map(Vec::len)),
    }
  }

  pub(crate) fn edge_indels(self, edge_key: GraphEdgeKey) -> Vec<InDel> {
    match self {
      Self::Dense(reconstruction) => reconstruction
        .partition
        .edge_indels(&reconstruction.edges.estimates, edge_key),
      Self::Sparse(reconstruction) => reconstruction.partition.edge_indels(edge_key),
    }
  }

  pub(crate) fn edge_mutations(
    self,
    graph: &Graph,
    edge_key: GraphEdgeKey,
    track: &MutationTrack,
  ) -> Result<Vec<Mutation>, Report> {
    combine_edge_mutations(self.edge_subs(graph, edge_key)?, &self.edge_indels(edge_key), track)
  }

  pub(crate) fn edge_effective_length(self, graph: &Graph, edge_key: GraphEdgeKey) -> Result<usize, Report> {
    match self {
      Self::Dense(reconstruction) => {
        reconstruction
          .partition
          .edge_effective_length(&reconstruction.node_states, graph, edge_key)
      },
      Self::Sparse(reconstruction) => reconstruction.partition.edge_effective_length(graph, edge_key),
    }
  }

  pub(crate) fn create_edge_contribution(self, edge_key: GraphEdgeKey) -> Result<OptimizationContribution, Report> {
    match self {
      Self::Dense(reconstruction) => reconstruction.partition.create_edge_contribution(
        &reconstruction.gtr,
        &reconstruction.edges.backward,
        &reconstruction.edges.forward,
        edge_key,
      ),
      Self::Sparse(reconstruction) => reconstruction.partition.create_edge_contribution(
        &reconstruction.gtr,
        &reconstruction.edges.backward,
        &reconstruction.edges.forward,
        edge_key,
      ),
    }
  }

  pub(crate) fn edge_indel_count(self, edge_key: GraphEdgeKey) -> usize {
    match self {
      Self::Dense(reconstruction) => reconstruction
        .partition
        .edge_indel_count(&reconstruction.edges.estimates, edge_key),
      Self::Sparse(reconstruction) => reconstruction.partition.edge_indel_count(edge_key),
    }
  }
}

#[derive(Clone, Debug)]
pub struct SparseReconstruction {
  pub(crate) partition: PartitionMarginalSparse,
  pub(crate) gtr: GTR,
  pub(crate) node_states: NodeMap<SparseNodeState>,
  pub(crate) edges: SparseMarginalEdges,
  pub(crate) layout: Option<PartitionLayout>,
}

impl SparseReconstruction {
  pub(crate) fn seeded(partition: PartitionMarginalSparse, gtr: GTR, node_states: NodeMap<SparseNodeState>) -> Self {
    Self {
      partition,
      gtr,
      node_states,
      edges: SparseMarginalEdges::default(),
      layout: None,
    }
  }

  #[must_use]
  pub(crate) fn with_imputation(self, impute: bool) -> Self {
    Self {
      partition: self.partition.with_imputation(impute),
      ..self
    }
  }

  /// The Fitch sequences of all nodes, rebuilt from those of the roots and the leaves
  pub(crate) fn fitch_sequences(&self, graph: &Graph) -> Result<NodeMap<Arc<Seq>>, Report> {
    fitch_node_sequences(
      &self.partition,
      &GraphSchedule::new(graph)?,
      &self.node_states,
      &NoopCancel,
    )
  }

  pub(crate) fn leaf_downs(&self) -> LeafDowns<'_> {
    LeafDowns {
      forward: &self.edges.forward,
      node_states: &self.node_states,
    }
  }

  pub(crate) fn supported_fitch_subs(&self, edge_key: GraphEdgeKey) -> impl Iterator<Item = &Sub> {
    let estimate = self.edges.estimates.get(edge_key);
    let empty: &[Sub] = &[];
    let fitch_subs = self
      .partition
      .obs_edges
      .get(edge_key)
      .map_or(empty, |edge| edge.fitch_subs());
    fitch_subs
      .iter()
      .filter(move |sub| estimate.is_none_or(|subs| subs.contains(sub)))
  }

  #[must_use]
  pub(crate) fn with_layout(self, layout: PartitionLayout) -> Self {
    Self {
      layout: Some(layout),
      ..self
    }
  }

  pub fn layout(&self) -> Option<&PartitionLayout> {
    self.layout.as_ref()
  }

  pub(crate) fn marginal_update(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<(Self, LogLh), Report> {
    let Self {
      partition,
      gtr,
      node_states,
      edges,
      layout,
    } = self;
    drop(edges);
    let update = partition.marginal_update(&gtr, graph, branch_lengths, &node_states, cancel)?;
    let MarginalUpdate {
      node_states,
      edges,
      log_lh,
    } = update;
    Ok((
      Self {
        partition,
        gtr,
        node_states,
        edges,
        layout,
      },
      log_lh,
    ))
  }

  #[must_use]
  pub(crate) fn with_total_length(self, total_length: usize) -> Self {
    Self {
      partition: self.partition.with_total_length(total_length),
      ..self
    }
  }

  pub(crate) fn with_estimated_rate(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    range_edge: RateRangeEdge,
    cancel: &dyn Cancel,
    log: &dyn LogSink,
  ) -> Result<(Self, RateChoice), Report> {
    let choice = estimate_gtr_rate(
      &self.partition,
      &self.gtr,
      &self.node_states,
      graph,
      branch_lengths,
      range_edge,
      cancel,
      log,
    )?;
    let mut gtr = self.gtr.clone();
    gtr.set_mu(choice.mu)?;
    Ok((self.with_gtr(gtr), choice))
  }

  #[must_use]
  pub(crate) fn with_gtr(self, gtr: GTR) -> Self {
    Self::seeded(self.partition, gtr, self.node_states).keeping_layout(self.layout)
  }

  pub(crate) fn transition_counts(
    &self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
  ) -> Result<MutationCounts, Report> {
    self.partition.count_transitions(
      &self.gtr,
      graph,
      branch_lengths,
      &self.node_states,
      &self.edges.backward,
      &self.edges.forward,
    )
  }

  pub(crate) fn reconcile_topology(self, graph: &Graph, merges: &[EdgeMergeInfo]) -> Result<Self, Report> {
    let live_nodes = live_node_keys(graph);
    let mut partition = self.partition;
    partition.reconcile_topology(graph, merges)?;
    Ok(
      Self::seeded(
        partition,
        self.gtr,
        reconcile_node_states(self.node_states, &live_nodes, SparseNodeState::empty),
      )
      .keeping_layout(self.layout),
    )
  }

  #[must_use]
  pub(crate) fn reconcile_node_states(self, graph: &Graph) -> Self {
    Self::seeded(
      self.partition,
      self.gtr,
      reconcile_node_states(self.node_states, &live_node_keys(graph), SparseNodeState::empty),
    )
    .keeping_layout(self.layout)
  }

  #[must_use]
  pub(crate) fn keeping_layout(self, layout: Option<PartitionLayout>) -> Self {
    Self { layout, ..self }
  }
}

#[derive(Clone, Debug)]
pub struct DenseReconstruction {
  pub(crate) partition: PartitionMarginalDense,
  pub(crate) gtr: GTR,
  pub(crate) node_states: NodeMap<DenseNodeState>,
  pub(crate) edges: DenseMarginalEdges,
  pub(crate) layout: Option<PartitionLayout>,
}

impl DenseReconstruction {
  pub(crate) fn seeded(partition: PartitionMarginalDense, gtr: GTR) -> Self {
    Self {
      partition,
      gtr,
      node_states: NodeMap::new(),
      edges: DenseMarginalEdges::default(),
      layout: None,
    }
  }

  #[must_use]
  pub(crate) fn with_layout(self, layout: PartitionLayout) -> Self {
    Self {
      layout: Some(layout),
      ..self
    }
  }

  #[must_use]
  pub(crate) fn with_total_length(self, total_length: usize) -> Self {
    Self {
      partition: self.partition.with_total_length(total_length),
      ..self
    }
  }

  #[must_use]
  pub(crate) fn reseeded(self) -> Self {
    Self {
      layout: self.layout,
      ..Self::seeded(self.partition, self.gtr)
    }
  }

  pub(crate) fn with_estimated_rate(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    range_edge: RateRangeEdge,
    cancel: &dyn Cancel,
    log: &dyn LogSink,
  ) -> Result<(Self, RateChoice), Report> {
    let choice = estimate_gtr_rate(
      &self.partition,
      &self.gtr,
      &self.node_states,
      graph,
      branch_lengths,
      range_edge,
      cancel,
      log,
    )?;
    let mut gtr = self.gtr.clone();
    gtr.set_mu(choice.mu)?;
    Ok((self.with_gtr(gtr), choice))
  }

  #[must_use]
  pub(crate) fn with_gtr(self, gtr: GTR) -> Self {
    Self {
      layout: self.layout,
      ..Self::seeded(self.partition, gtr)
    }
  }

  pub(crate) fn transition_counts(
    &self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
  ) -> Result<MutationCounts, Report> {
    self.partition.count_transitions(
      &self.gtr,
      graph,
      branch_lengths,
      &self.node_states,
      &self.edges.backward,
      &self.edges.forward,
    )
  }

  pub(crate) fn marginal_update(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<(Self, LogLh), Report> {
    let Self {
      partition,
      gtr,
      node_states,
      edges,
      layout,
    } = self;
    drop(node_states);
    drop(edges);
    let update = partition.marginal_update(&gtr, graph, branch_lengths, &(), cancel)?;
    let MarginalUpdate {
      node_states,
      edges,
      log_lh,
    } = update;
    Ok((
      Self {
        partition,
        gtr,
        node_states,
        edges,
        layout,
      },
      log_lh,
    ))
  }
}
