use crate::ancestral::params::AncestralParams;
use crate::ancestral::plan::{ReconstructedPartition, ReconstructionOptions, reconstruct_partitions, resolve_plan};
use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::Cancel;
use crate::error::OperationError;
use crate::partition::alignment_sequences::{StreamOptions, stream_alignment_sequences};
use crate::partition::assembly::alignment_groups;
use crate::partition::result::{AlignmentOutcome, AlignmentResult, PartitionResult, alignment_results};
use crate::progress::{LogSink, StageSink};
use crate::progress_warn;
use crate::seq::alignment::AncestralInput;
use crate::seq::sink::SeqStream;
use itertools::Itertools;
use std::collections::BTreeSet;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::make_report;
use treetime_utils::sync::random::get_random_number_generator;

const SUBSTITUTION_EXCESS_LIMIT: f64 = 10.0;

pub fn run(
  params: &AncestralParams,
  input: AncestralInput,
  seq_stream: Option<SeqStream<'_>>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<AncestralOutput, OperationError> {
  let method = resolve_plan(params)?;
  if input.sequences.is_empty() {
    return Err(OperationError::InvalidInput(make_report!(
      "Ancestral reconstruction requires at least one alignment"
    )));
  }
  let options = ReconstructionOptions::new(params.impute_missing_data, params.sample_from_profile);
  let mut rng = get_random_number_generator(params.seed);
  let branch_lengths = branch_lengths_or_zero(&input.branch_lengths());
  let AncestralInput {
    graph,
    sequences,
    scopes,
    ..
  } = input;
  let split = sequences.split().map_err(OperationError::classify)?;
  let alignments = split.alignments.clone();
  let reconstructed = reconstruct_partitions(
    &graph,
    scopes.as_ref(),
    method,
    split,
    &branch_lengths,
    &options,
    &mut rng,
    cancel,
    stages,
    log,
  )
  .map_err(OperationError::classify)?;
  let estimated_rates = reconstructed
    .iter()
    .filter(|partition| !partition.given_rate)
    .map(|partition| partition.layout.alignment)
    .collect::<BTreeSet<_>>();
  let (outcomes, partitions) = ancestral_results(params, &graph, reconstructed, seq_stream)?;
  let alignments = alignment_results(alignments, outcomes).map_err(OperationError::InferenceFailed)?;
  for alignment in alignments
    .iter()
    .filter(|alignment| !estimated_rates.contains(&alignment.number))
  {
    warn_branch_lengths_beyond_substitutions(alignment, &partitions, &branch_lengths, log);
  }
  Ok(AncestralOutput {
    alignments,
    partitions,
    graph,
  })
}

#[derive(Debug)]
pub struct AncestralOutput {
  pub alignments: Vec<AlignmentResult>,
  pub partitions: Vec<PartitionResult>,
  pub graph: Graph,
}

fn warn_branch_lengths_beyond_substitutions(
  alignment: &AlignmentResult,
  partitions: &[PartitionResult],
  branch_lengths: &EdgeMap<f64>,
  log: &dyn LogSink,
) {
  let Some(sequences) = &alignment.sequences else {
    return;
  };
  let rate_sites: f64 = partitions
    .iter()
    .filter(|partition| partition.alignment == alignment.number)
    .filter_map(|partition| Some(partition.model.as_ref()?.gtr().mu() * partition.sites.to_f64_exact()))
    .sum();
  let tree_length: f64 = sequences
    .edge_mutation_counts
    .keys()
    .map(|edge_key| branch_lengths[edge_key])
    .sum();
  let expected = rate_sites * tree_length;
  let reconstructed: usize = sequences.edge_mutation_counts.values().sum();
  let excess = expected / reconstructed.max(1).to_f64_exact();
  if excess > SUBSTITUTION_EXCESS_LIMIT {
    progress_warn!(
      log,
      "Alignment {} ('{}'): under the given substitution rate `mu`, the branch lengths imply {expected:.0} \
       substitutions, {excess:.0} times the {reconstructed} substitutions of the reconstruction. The given `mu` does \
       not match the unit of the branch lengths, for example on a tree in years such as the time tree of `timetree`, \
       and gives wrong ancestral sequences: with --model-file, give a tree in years with --branch-length-unit years \
       and the model document of its `timetree` run; otherwise leave `mu` out of the model parameters, so that \
       `ancestral` estimates the rate from the data, or pass a tree in substitutions per site, such as the divergence \
       tree of `timetree` (`--output-divergence-tree-nwk`)",
      alignment.number,
      alignment.path.display(),
    );
  }
}

fn ancestral_results(
  params: &AncestralParams,
  graph: &Graph,
  reconstructed: Vec<ReconstructedPartition>,
  mut seq_stream: Option<SeqStream<'_>>,
) -> Result<(Vec<AlignmentOutcome>, Vec<PartitionResult>), OperationError> {
  let groups = alignment_groups(
    reconstructed
      .iter()
      .map(|partition| (Some(&partition.layout), partition.layout.columns.len())),
  )
  .map_err(OperationError::InferenceFailed)?;
  let stream_options = StreamOptions {
    include_leaves: params.include_leaves,
    report_unknown: params.report_ambiguous,
  };
  let reconstructions = reconstructed
    .iter()
    .map(|reconstructed| &reconstructed.partition)
    .collect_vec();
  let outcomes = groups
    .iter()
    .map(|group| {
      let sequences = stream_alignment_sequences(
        graph,
        group,
        &group.members(&reconstructions),
        stream_options,
        seq_stream.as_mut().map(SeqStream::reborrow),
      )?;
      Ok(AlignmentOutcome {
        alignment: group.alignment(),
        indel_rate: None,
        sequences: Some(sequences),
      })
    })
    .collect::<Result<Vec<_>, OperationError>>()?;
  let partitions = reconstructed
    .into_iter()
    .map(
      |ReconstructedPartition {
         layout,
         model_name,
         partition,
         ..
       }| {
        let log_lh = partition.log_lh(graph).map_err(OperationError::classify)?;
        Ok(PartitionResult::new(
          &layout,
          model_name,
          partition.model().cloned(),
          log_lh,
        ))
      },
    )
    .collect::<Result<Vec<_>, OperationError>>()?;
  Ok((outcomes, partitions))
}
