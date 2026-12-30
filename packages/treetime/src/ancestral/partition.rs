use crate::alphabet::alphabet::Alphabet;
use crate::error::OperationError;
use crate::gtr::gtr::GTR;
use crate::partition::alignment_sequences::{PartitionSequences, StreamOptions};
use crate::partition::fitch::partition::PartitionFitch;
use crate::partition::history::History;
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::reconstruction::MarginalReconstruction;
use crate::seq::indel::InDel;
use crate::seq::mutation::{SequenceMutations, stream_sequence_mutations};
use crate::seq::sink::{AmbiguousSites, SeqStream, SeqTrack};
use eyre::Report;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{LogLh, Seq};
use treetime_utils::interval::range_intersection::range_intersection_iter;

#[expect(
  clippy::large_enum_variant,
  reason = "a run holds one value per alignment file, a handful at most, so boxing the large variant saves no meaningful memory"
)]
pub(crate) enum AncestralPartition {
  Fitch {
    partition: PartitionFitch,
    impute: bool,
  },
  Marginal {
    reconstruction: MarginalReconstruction,
    sampled: NodeMap<Seq>,
    impute: bool,
  },
}

impl AncestralPartition {
  pub(crate) fn gtr(&self) -> Option<&GTR> {
    match self {
      Self::Fitch { .. } => None,
      Self::Marginal { reconstruction, .. } => Some(reconstruction.gtr()),
    }
  }

  pub(crate) fn log_lh(&self, graph: &Graph) -> Result<Option<LogLh>, Report> {
    match self {
      Self::Fitch { .. } => Ok(None),
      Self::Marginal { reconstruction, .. } => reconstruction.graph_log_lh(graph).map(Some),
    }
  }
}

impl PartitionSequences for AncestralPartition {
  fn history(&self) -> Option<(History<'_>, bool)> {
    match self {
      Self::Fitch { partition, impute } => Some((History::Fitch(partition), *impute)),
      Self::Marginal {
        reconstruction: MarginalReconstruction::Sparse(part),
        sampled,
        impute,
      } if sampled.is_empty() => Some((History::Marginal(part), *impute)),
      Self::Marginal { .. } => None,
    }
  }

  fn inheritance(&self) -> &Inheritance {
    match self {
      Self::Fitch { partition, .. } => &partition.inheritance,
      Self::Marginal { reconstruction, .. } => reconstruction.view().inheritance(),
    }
  }

  fn alphabet(&self) -> &Alphabet {
    match self {
      Self::Fitch { partition, .. } => &partition.alphabet,
      Self::Marginal { reconstruction, .. } => reconstruction.alphabet(),
    }
  }

  fn stream_sequences(
    &self,
    graph: &Graph,
    track: SeqTrack<'_>,
    options: StreamOptions,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError> {
    if let Self::Fitch { partition, impute } = self {
      return History::Fitch(partition).stream(graph, *impute, track, options, sink);
    }
    if let Self::Marginal {
      reconstruction,
      sampled,
      impute,
    } = self
      && sampled.is_empty()
    {
      return reconstruction.stream_sequences(graph, *impute, track, options, sink);
    }
    stream_sequence_mutations(
      graph,
      self.inheritance(),
      self.alphabet(),
      track,
      options.include_leaves,
      options.report_unknown,
      |node_key| self.node_sequence(graph, node_key),
      |node_key, threshold| self.node_ambiguity(graph, node_key, threshold),
      |edge_key| self.edge_indels(edge_key),
      sink,
    )
  }

  fn node_ambiguity(
    &self,
    graph: &Graph,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    match self {
      Self::Marginal {
        reconstruction,
        sampled,
        impute,
      } if !sampled.contains_key(node_key) => reconstruction.node_ambiguity(graph, *impute, node_key, threshold),
      Self::Fitch { .. } | Self::Marginal { .. } => Ok(AmbiguousSites::new()),
    }
  }

  fn node_sequence(&self, graph: &Graph, node_key: GraphNodeKey) -> Result<Seq, Report> {
    match self {
      Self::Fitch { partition, impute } => {
        History::Fitch(partition).sequence(&GraphSchedule::new(graph)?, node_key, *impute)
      },
      Self::Marginal {
        reconstruction: MarginalReconstruction::Sparse(part),
        sampled,
        impute,
      } if !sampled.is_empty() && !part.partition.obs_nodes()[&node_key].ranges.unknown.is_empty() => {
        let schedule = GraphSchedule::new(graph)?;
        let history = History::Marginal(part);
        let mut seq = sampled
          .get(node_key)
          .cloned()
          .map_or_else(|| history.sequence(&schedule, node_key, *impute), Ok)?;
        if *impute || history.inheritance().children(&schedule, node_key).next().is_some() {
          let mut key = node_key;
          let mut missing = part.partition.obs_nodes()[&key].ranges.unknown.clone();
          while !missing.is_empty() {
            let Some((parent, _)) = history.inheritance().sole_parent(&schedule, key)? else {
              break;
            };
            if let Some(source) = sampled.get(parent) {
              for &(start, end) in &missing {
                seq[start..end].copy_from_slice(&source[start..end]);
              }
            }
            key = parent;
            missing =
              range_intersection_iter([&missing, &part.partition.obs_nodes()[&key].ranges.unknown].into_iter())
                .collect();
          }
        }
        Ok(seq)
      },
      Self::Marginal {
        reconstruction,
        sampled,
        impute,
      } => sampled
        .get(node_key)
        .cloned()
        .map_or_else(|| reconstruction.node_sequence(graph, *impute, node_key), Ok),
    }
  }

  fn edge_indels(&self, edge_key: GraphEdgeKey) -> Vec<InDel> {
    match self {
      Self::Fitch { partition, .. } => partition.edge_indels(edge_key),
      Self::Marginal { reconstruction, .. } => reconstruction.edge_indels(edge_key),
    }
  }
}
