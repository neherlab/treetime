use crate::alphabet::alphabet::Alphabet;
use crate::error::OperationError;
use crate::partition::assembly::{AlignmentGroup, AlignmentLayout};
use crate::partition::history::{History, stream_preorder};
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::reconstruction::ReconstructionRef;
use crate::partition::result::AlignmentSequences;
use crate::seq::indel::{InDel, InDelKind};
use crate::seq::mutation::{EdgeCalls, MutationEvent, MutationTrack, SequenceMutations, Sub, emit_sequences};
use crate::seq::sink::{AmbiguousSites, SeqStream, SeqTrack};
use eyre::Report;
use itertools::Itertools;
use std::collections::BTreeMap;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::{make_internal_error, make_internal_report};

pub(crate) fn stream_alignment_sequences<P: PartitionSequences>(
  graph: &Graph,
  group: &AlignmentGroup,
  partitions: &[P],
  options: StreamOptions,
  sink: Option<SeqStream<'_>>,
) -> Result<AlignmentSequences, OperationError> {
  let track = SeqTrack::Nuc(group.alignment());
  let StreamOptions {
    include_leaves,
    report_unknown,
  } = options;
  let alphabet = partitions
    .first()
    .ok_or_else(no_partitions)
    .map_err(OperationError::InferenceFailed)?
    .alphabet();
  let histories = partitions
    .iter()
    .map(PartitionSequences::history)
    .collect::<Option<Vec<_>>>();
  let finish = |mutations| AlignmentSequences::new(mutations, alphabet);
  if group.layout.is_whole() {
    let mutations = partitions[0].stream_sequences(graph, track, include_leaves, report_unknown, sink)?;
    return finish(mutations).map_err(OperationError::InferenceFailed);
  }
  let mut sink = sink;
  let mutations = if let (Some(histories), Some(stream)) = (&histories, sink.as_mut()) {
    let schedule = GraphSchedule::new(graph).map_err(OperationError::classify)?;
    for (history, _) in histories {
      history
        .inheritance()
        .require_one_parent(&schedule)
        .map_err(OperationError::classify)?;
    }
    let output = stream_preorder(
      graph,
      &schedule,
      histories,
      Some(&group.layout),
      track,
      (include_leaves, report_unknown),
      stream.reborrow(),
    )?;
    sink = None;
    output
  } else {
    partitions
      .iter()
      .map(|partition| partition.stream_sequences(graph, track, include_leaves, report_unknown, None))
      .try_collect()?
  };
  let mutations = assemble_sequence_mutations(
    &group.layout,
    mutations,
    |member, edge_key| partitions[member].edge_indels(edge_key),
    &track.mutation_track(),
    Some((graph, alphabet.unknown())),
  )
  .map_err(OperationError::classify)?;
  if let Some(sink) = sink {
    emit_sequences(
      graph,
      partitions[0].inheritance(),
      track,
      include_leaves,
      |node_key| {
        let sequences: Vec<Seq> = partitions
          .iter()
          .map(|partition| partition.node_sequence(graph, node_key))
          .try_collect()?;
        group.layout.assemble_sequence(&sequences)
      },
      |node_key, threshold| {
        let sites: Vec<AmbiguousSites> = partitions
          .iter()
          .map(|partition| partition.node_ambiguity(graph, node_key, threshold))
          .try_collect()?;
        group.layout.assemble_ambiguity(&sites)
      },
      sink,
    )?;
  }
  finish(mutations).map_err(OperationError::InferenceFailed)
}

pub(crate) fn assemble_sequence_mutations(
  layout: &AlignmentLayout,
  mutations: Vec<SequenceMutations>,
  edge_indels: impl Fn(usize, GraphEdgeKey) -> Vec<InDel>,
  track: &MutationTrack,
  leaf_calls: Option<(&Graph, AsciiChar)>,
) -> Result<SequenceMutations, Report> {
  if layout.is_whole() {
    let [mutations] = <[SequenceMutations; 1]>::try_from(mutations)
      .map_err(|mutations| make_internal_report!("A whole alignment has {} partition results", mutations.len()))?;
    return Ok(mutations);
  }
  let root_sequences = mutations
    .iter()
    .map(|mutations| mutations.root_sequence.clone())
    .collect_vec();
  let root_sequence = layout.assemble_sequence(&root_sequences)?;
  let edge_mutations = mutations
    .first()
    .ok_or_else(no_partitions)?
    .edge_mutations
    .keys()
    .map(|edge_key| -> Result<_, Report> {
      let mut indels = Vec::with_capacity(mutations.len());
      let streams = mutations
        .iter()
        .enumerate()
        .map(|(member, part)| {
          let calls = part
            .edge_mutations
            .get(edge_key)
            .ok_or_else(|| make_internal_report!("A partition has no mutations on edge {edge_key}"))?;
          let mut pieces = edge_indels(member, edge_key);
          let reported: BTreeMap<_, _> = calls
            .iter()
            .filter_map(|call| match &call.event {
              MutationEvent::Insertion(segment) => Some(((InDelKind::Insertion, segment.range), segment)),
              MutationEvent::Deletion(segment) => Some(((InDelKind::Deletion, segment.range), segment)),
              MutationEvent::Substitution(_) | MutationEvent::UnknownRun(_) => None,
            })
            .collect();
          if reported.len() != pieces.len() {
            return make_internal_error!(
              "A partition reports {} indels on edge {edge_key}, but the edge holds {}",
              reported.len(),
              pieces.len()
            );
          }
          for piece in &mut pieces {
            let segment = reported.get(&(piece.kind, piece.range)).ok_or_else(|| {
              make_internal_report!("A partition reports no output for indel {piece} on edge {edge_key}")
            })?;
            piece.seq.clone_from(&segment.sequence);
          }
          indels.push(pieces);
          Ok(
            calls
              .iter()
              .flat_map(|m| m.event.substitutions())
              .map(move |sub| Sub::new(sub.reff(), layout.column(member, sub.pos())?, sub.qry())),
          )
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let unknown = match leaf_calls {
        Some((graph, unknown)) if graph.is_leaf(graph.edge_endpoints(edge_key)?.1) => Some(unknown),
        _ => None,
      };
      let mut calls = EdgeCalls::new(track, unknown);
      for sub in streams
        .into_iter()
        .kmerge_by(|a, b| a.as_ref().ok().map(Sub::pos) < b.as_ref().ok().map(Sub::pos))
      {
        calls.push(sub?);
      }
      Ok((edge_key, calls.finish(&layout.assemble_indels(&indels)?)?))
    })
    .try_collect::<_, _, Report>()?;
  Ok(SequenceMutations {
    root_sequence,
    edge_mutations,
  })
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct StreamOptions {
  pub(crate) include_leaves: bool,
  pub(crate) report_unknown: bool,
}

impl<P: PartitionSequences + ?Sized> PartitionSequences for &P {
  fn history(&self) -> Option<(History<'_>, bool)> {
    (**self).history()
  }
  fn inheritance(&self) -> &Inheritance {
    (**self).inheritance()
  }

  fn alphabet(&self) -> &Alphabet {
    (**self).alphabet()
  }

  fn node_sequence(&self, graph: &Graph, node_key: GraphNodeKey) -> Result<Seq, Report> {
    (**self).node_sequence(graph, node_key)
  }

  fn node_ambiguity(
    &self,
    graph: &Graph,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    (**self).node_ambiguity(graph, node_key, threshold)
  }

  fn edge_indels(&self, edge_key: GraphEdgeKey) -> Vec<InDel> {
    (**self).edge_indels(edge_key)
  }

  fn stream_sequences(
    &self,
    graph: &Graph,
    track: SeqTrack<'_>,
    include_leaves: bool,
    report_unknown: bool,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError> {
    (**self).stream_sequences(graph, track, include_leaves, report_unknown, sink)
  }
}

pub(crate) trait PartitionSequences {
  fn history(&self) -> Option<(History<'_>, bool)>;

  fn inheritance(&self) -> &Inheritance;

  fn alphabet(&self) -> &Alphabet;

  fn node_sequence(&self, graph: &Graph, node_key: GraphNodeKey) -> Result<Seq, Report>;

  fn node_ambiguity(
    &self,
    graph: &Graph,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report>;

  fn edge_indels(&self, edge_key: GraphEdgeKey) -> Vec<InDel>;

  fn stream_sequences(
    &self,
    graph: &Graph,
    track: SeqTrack<'_>,
    include_leaves: bool,
    report_unknown: bool,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError>;
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct ImputedReconstruction<'a> {
  pub(crate) reconstruction: ReconstructionRef<'a>,
  pub(crate) impute: bool,
}

impl PartitionSequences for ImputedReconstruction<'_> {
  fn history(&self) -> Option<(History<'_>, bool)> {
    match self.reconstruction {
      ReconstructionRef::Sparse(part) => Some((History::Marginal(part), self.impute)),
      ReconstructionRef::Dense(_) => None,
    }
  }

  fn inheritance(&self) -> &Inheritance {
    self.reconstruction.inheritance()
  }

  fn alphabet(&self) -> &Alphabet {
    self.reconstruction.alphabet()
  }

  fn node_sequence(&self, graph: &Graph, node_key: GraphNodeKey) -> Result<Seq, Report> {
    self.reconstruction.node_sequence(graph, self.impute, node_key)
  }

  fn node_ambiguity(
    &self,
    graph: &Graph,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    self
      .reconstruction
      .node_ambiguity(graph, self.impute, node_key, threshold)
  }

  fn edge_indels(&self, edge_key: GraphEdgeKey) -> Vec<InDel> {
    self.reconstruction.edge_indels(edge_key)
  }

  fn stream_sequences(
    &self,
    graph: &Graph,
    track: SeqTrack<'_>,
    include_leaves: bool,
    report_unknown: bool,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError> {
    self
      .reconstruction
      .stream_sequences(graph, self.impute, track, include_leaves, report_unknown, sink)
  }
}

fn no_partitions() -> Report {
  make_internal_report!("An alignment has no partition results to assemble")
}
