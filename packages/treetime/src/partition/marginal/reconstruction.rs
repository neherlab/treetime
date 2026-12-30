use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::error::OperationError;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::MutationCounts;
use crate::gtr::refinement::{RateChoice, RateRangeEdge, estimate_gtr_rate, gtr_log_lh};
use crate::partition::alignment_sequences::StreamOptions;
use crate::partition::history::History;
use crate::partition::marginal::dense::partition::{DenseMarginalEdges, PartitionMarginalDense};
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::sample::{Resolve, SampleMode};
use crate::partition::marginal::sequences::sample_internal_sequences;
use crate::partition::marginal::shared::reconcile::{live_node_keys, reconcile_node_states};
use crate::partition::marginal::shared::update::{MarginalPasses, MarginalUpdate, TransitionCounts};
use crate::partition::marginal::sparse::message::posterior_rows;
use crate::partition::marginal::sparse::partition::{PartitionMarginalSparse, SparseMarginalEdges};
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::reconstruct::{
  LeafPosterior, internal_ambiguity, map_seq, map_seq_sampled, root_tip_ambiguity,
};
use crate::partition::marginal::sparse::sequences::{fitch_sequence, fitch_states_through_deletions, likelihood_keys};
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::resolve::PartitionLayout;
use crate::partition::storage::dense::DenseNodeState;
use crate::partition::storage::sparse::{MissingRows, NodePosterior, SparseNodeState};
use crate::progress::LogSink;
use crate::seq::indel::InDel;
use crate::seq::mutation::{
  Mutation, MutationTrack, SequenceMutations, Sub, combine_edge_mutations, stream_sequence_mutations,
};
use crate::seq::overlay::SeqOverlay;
use crate::seq::sink::{AmbiguousSites, SeqStream, SeqTrack};
use eyre::Report;
use rand::Rng;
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
    match self {
      Self::Dense(reconstruction) => {
        reconstruction
          .partition
          .sample_sequences(graph, &reconstruction.node_states, sample_mode, rng)
      },
      Self::Sparse(reconstruction) => reconstruction.sample_sequences(graph, sample_mode, rng),
    }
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
    options: StreamOptions,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError> {
    self.view().stream_sequences(graph, impute, track, options, sink)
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
      Self::Sparse(reconstruction) => {
        let schedule = GraphSchedule::new(graph)?;
        History::Marginal(reconstruction).sequence(&schedule, node_key, impute)
      },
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
      Self::Sparse(reconstruction) => reconstruction.node_ambiguity(graph, impute, node_key, threshold),
    }
  }

  pub(crate) fn stream_sequences(
    self,
    graph: &Graph,
    impute: bool,
    track: SeqTrack<'_>,
    options: StreamOptions,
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
        options.include_leaves,
        options.report_unknown,
        node_sequence,
        node_ambiguity,
        |edge_key| self.edge_indels(edge_key),
        sink,
      );
    };
    History::Marginal(reconstruction).stream(graph, impute, track, options, sink)
  }

  pub(crate) fn ancestral_snapshot(self, graph: &Graph) -> Result<NodeMap<SeqOverlay>, Report> {
    match self {
      Self::Dense(reconstruction) => Ok(
        graph
          .get_internal_nodes()
          .map(|node| {
            let sequence = reconstruction
              .partition
              .extract_ancestral_sequence(&reconstruction.node_states, node.key());
            (node.key(), sequence)
          })
          .collect(),
      ),
      Self::Sparse(reconstruction) => History::Marginal(reconstruction).internal_overlays(&GraphSchedule::new(graph)?),
    }
  }

  pub(crate) fn root_sequence(self, graph: &Graph) -> Result<Seq, Report> {
    match self {
      Self::Dense(reconstruction) => reconstruction
        .partition
        .root_sequence(&reconstruction.node_states, graph),
      Self::Sparse(reconstruction) => reconstruction.root_sequence(graph),
    }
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
      Self::Sparse(reconstruction) => reconstruction.resolved_indels(edge_key).to_vec(),
    }
  }

  pub(crate) fn edge_mutations(self, graph: &Graph, track: &MutationTrack) -> Result<EdgeMap<Vec<Mutation>>, Report> {
    match self {
      Self::Dense(_) => graph
        .get_edges()
        .filter(|edge| self.carries(edge.key()))
        .map(|edge| {
          let edge_key = edge.key();
          let mutations = combine_edge_mutations(self.edge_subs(graph, edge_key)?, &self.edge_indels(edge_key), track)?;
          Ok((edge_key, mutations))
        })
        .collect(),
      Self::Sparse(reconstruction) => History::Marginal(reconstruction).edge_mutations(graph, track),
    }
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
  pub(crate) fn resolved_indels(&self, key: GraphEdgeKey) -> &[InDel] {
    self
      .edges
      .forward
      .get(key)
      .and_then(|f| f.resolved_indels.as_deref())
      .unwrap_or_else(|| &self.partition.obs_edges()[&key].indels)
  }

  pub(crate) fn seeded(partition: PartitionMarginalSparse, gtr: GTR, node_states: NodeMap<SparseNodeState>) -> Self {
    Self {
      partition,
      gtr,
      node_states,
      edges: SparseMarginalEdges::default(),
      layout: None,
    }
  }

  #[cfg(test)]
  pub(crate) fn fitch_sequences(&self, graph: &Graph) -> Result<NodeMap<std::sync::Arc<Seq>>, Report> {
    crate::test_utils::fitch_node_sequences(
      &self.partition,
      &GraphSchedule::new(graph)?,
      &self.node_states,
      &crate::cancel::NoopCancel,
    )
  }

  #[cfg(test)]
  pub(crate) fn likelihood_keys(&self, graph: &Graph) -> Result<NodeMap<Seq>, Report> {
    let schedule = GraphSchedule::new(graph)?;
    let states = PathStates::new(&self.partition, &schedule)?;
    self
      .fitch_sequences(graph)?
      .iter()
      .map(|(key, sequence)| {
        Ok((
          key,
          likelihood_keys(&self.partition, &schedule, Some(&states), key, (**sequence).clone())?,
        ))
      })
      .collect()
  }

  pub(crate) fn leaf_posterior(
    &self,
    schedule: &GraphSchedule<'_>,
    parent: GraphNodeKey,
    edge: GraphEdgeKey,
  ) -> Result<LeafPosterior<'_>, Report> {
    let part = &self.partition;
    let edge = &self.edges.forward[&edge];
    let root = part.inheritance().root(schedule)?;
    let parent_states = fitch_states_through_deletions(part, schedule, parent)?;
    Ok(LeafPosterior {
      edge,
      pi: self.gtr.pi(),
      parent_keys: likelihood_keys(part, schedule, None, parent, parent_states.states.clone())?,
      parent_states,
      unobserved: &part.obs_nodes()[&root].ranges.unknown,
      transition: self.gtr.expQt(edge.branch_length),
      alphabet: &part.alphabet,
    })
  }

  fn node_ambiguity(
    &self,
    graph: &Graph,
    impute: bool,
    key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    let schedule = GraphSchedule::new(graph)?;
    let part = &self.partition;
    if part.inheritance().children(&schedule, key).next().is_some() {
      let sequence = fitch_sequence(part, &schedule, key)?;
      return Ok(internal_ambiguity(
        &self.node_posterior(&schedule, key)?,
        &sequence,
        &part.alphabet,
        threshold,
      ));
    }
    let obs = &part.obs_nodes()[&key];
    if !impute || (obs.ranges.unknown.is_empty() && obs.fitch.variable.is_empty()) {
      return Ok(AmbiguousSites::new());
    }
    let Some((parent, edge)) = part.inheritance().sole_parent(&schedule, key)? else {
      return Ok(root_tip_ambiguity(
        &self.node_posterior(&schedule, key)?,
        obs,
        part.root_sequence(),
        &part.alphabet,
        threshold,
      ));
    };
    Ok(self.leaf_posterior(&schedule, parent, edge)?.ambiguity(obs, threshold))
  }

  /// The posterior of a node at every site. Where its subtree has no data, the message of its parent edge propagated
  /// along the edge, times the prior; the equilibrium at a root.
  pub(crate) fn node_posterior(
    &self,
    schedule: &GraphSchedule<'_>,
    key: GraphNodeKey,
  ) -> Result<NodePosterior<'_>, Report> {
    self.node_posterior_with(schedule, None, key)
  }

  pub(crate) fn node_posterior_with(
    &self,
    schedule: &GraphSchedule<'_>,
    states: Option<&PathStates<'_>>,
    key: GraphNodeKey,
  ) -> Result<NodePosterior<'_>, Report> {
    let Some((parent, edge)) = self.partition.inheritance().sole_parent(schedule, key)? else {
      return Ok(self.root_posterior(key));
    };
    let node = &self.node_states[&key];
    if node.no_data.is_empty() {
      return Ok(NodePosterior {
        node,
        missing: MissingRows::default(),
        references: None,
      });
    }
    let forward = &self.edges.forward[&edge];
    Ok(NodePosterior {
      node,
      missing: posterior_rows(
        &forward.msg_to_child,
        &node.no_data,
        &self.gtr.expQt(forward.branch_length),
        self.gtr.pi(),
      ),
      references: Some(likelihood_keys(
        &self.partition,
        schedule,
        states,
        parent,
        fitch_states_through_deletions(&self.partition, schedule, parent)?.states,
      )?),
    })
  }

  /// The posterior of a root: the equilibrium where no leaf has data.
  pub(crate) fn root_posterior(&self, key: GraphNodeKey) -> NodePosterior<'_> {
    let node = &self.node_states[&key];
    NodePosterior {
      node,
      missing: MissingRows::uniform(
        &node.no_data,
        &self.gtr.pi().iter().copied().collect(),
        &self.partition.alphabet,
      ),
      references: None,
    }
  }

  pub(crate) fn root_sequence(&self, graph: &Graph) -> Result<Seq, Report> {
    let schedule = GraphSchedule::new(graph)?;
    let root_key = self.partition.inheritance().root(&schedule)?;
    let sequence = fitch_sequence(&self.partition, &schedule, root_key)?;
    Ok(map_seq(
      &self.node_posterior(&schedule, root_key)?,
      &sequence,
      &self.partition.alphabet,
    ))
  }

  pub(crate) fn sample_sequences(
    &self,
    graph: &Graph,
    sample_mode: SampleMode,
    rng: &mut dyn Rng,
  ) -> Result<NodeMap<Seq>, Report> {
    let schedule = GraphSchedule::new(graph)?;
    let partition = &self.partition;
    let states = PathStates::new(partition, &schedule)?;
    sample_internal_sequences(graph, partition.inheritance(), sample_mode, |key| {
      let sequence = fitch_sequence(partition, &schedule, key)?;
      Ok(map_seq_sampled(
        &self.node_posterior_with(&schedule, Some(&states), key)?,
        &sequence,
        &partition.alphabet,
        &mut Resolve::Sample(&mut *rng),
      ))
    })
  }

  pub(crate) fn supported_fitch_subs(&self, edge_key: GraphEdgeKey) -> impl Iterator<Item = &Sub> {
    let estimate = self.edges.estimates.get(edge_key);
    let empty: &[Sub] = &[];
    let fitch_subs = self
      .partition
      .obs_edges()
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
    drop(node_states);
    let update = partition.marginal_update(&gtr, graph, branch_lengths, cancel)?;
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
  fn with_gtr(self, gtr: GTR) -> Self {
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
        reconcile_node_states(self.node_states, &live_nodes, SparseNodeState::default),
      )
      .keeping_layout(self.layout),
    )
  }

  #[must_use]
  pub(crate) fn reconcile_node_states(self, graph: &Graph) -> Self {
    Self::seeded(
      self.partition,
      self.gtr,
      reconcile_node_states(self.node_states, &live_node_keys(graph), SparseNodeState::default),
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
  fn with_gtr(self, gtr: GTR) -> Self {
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
    let update = partition.marginal_update(&gtr, graph, branch_lengths, cancel)?;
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
