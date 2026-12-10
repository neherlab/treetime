use crate::alphabet::alphabet::Alphabet;
use crate::ancestral::fitch::ancestral_reconstruction_fitch;
use crate::ancestral::params::AncestralParams;
use crate::ancestral::params::MethodAncestral;
use crate::ancestral::partition::AncestralPartition;
use crate::ancestral::rates::estimate_rates_and_shapes;
use crate::cancel::Cancel;
use crate::error::OperationError;
use crate::gtr::gamma::NO_RATE_VARIATION;
use crate::gtr::get_gtr::{GtrModel, GtrModelName};
use crate::partition::create::{
  PartitionInput, Representation, build_marginal_partition, build_marginal_partitions, segment_inheritances,
};
use crate::partition::fitch::passes::create_inherited_fitch_partition;
use crate::partition::marginal::reconstruction::MarginalReconstruction;
use crate::partition::marginal::sample::SampleMode;
use crate::partition::rate_rule::RateRule;
use crate::partition::resolve::PartitionLayout;
use crate::partition::share::ShareGroup;
use crate::partition::split::{AlignmentInfo, PartitionData, SplitInput, SplitPartition};
use crate::progress::{LogSink, StageSink};
use crate::seq::alignment::NodeSeqInput;
use crate::{progress_info, progress_warn};
use eyre::Report;
use itertools::{Itertools, izip};
use rand::Rng;
use std::num::NonZeroUsize;
use std::sync::Arc;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::scope::{EdgeScopes, Inheritance};
use treetime_utils::{make_internal_report, make_report};

const ANCESTRAL_RATE_RULE: RateRule = RateRule::Estimated;

pub(crate) fn resolve_plan(params: &AncestralParams) -> Result<ReconstructionMethod, OperationError> {
  if params.sample_from_profile != SampleMode::Argmax && params.method != MethodAncestral::Marginal {
    return Err(OperationError::InvalidParams(make_report!(
      "--sample-from-profile={:?} requires --method-anc=marginal. Posterior sampling is only defined \
       for marginal reconstruction; {:?} has no posterior profile to sample.",
      params.sample_from_profile,
      params.method
    )));
  }

  match params.method {
    MethodAncestral::Parsimony => Ok(ReconstructionMethod::Fitch),
    MethodAncestral::Marginal => Ok(ReconstructionMethod::Marginal(Representation::resolve(params.dense))),
  }
}

#[expect(
  clippy::too_many_arguments,
  reason = "the partition inputs come from the command and the random generator, cancellation, stage and log sinks are run services of the caller; no type holds both groups"
)]
pub(crate) fn reconstruct_partitions(
  graph: &Graph,
  scopes: Option<&Arc<EdgeScopes>>,
  method: ReconstructionMethod,
  input: SplitInput,
  branch_lengths: &EdgeMap<f64>,
  options: &ReconstructionOptions,
  rng: &mut dyn Rng,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<Vec<ReconstructedPartition>, Report> {
  let SplitInput {
    alignments,
    partitions,
    share_groups,
  } = input;
  let (heads, inputs): (Vec<_>, Vec<_>) = partitions
    .into_iter()
    .map(
      |SplitPartition {
         data,
         model,
         gamma_categories,
       }| {
        let PartitionData {
          layout,
          alphabet,
          nodes,
        } = data;
        ((layout, model), (gamma_categories, alphabet, nodes))
      },
    )
    .unzip();
  let inheritances = segment_inheritances(scopes, alignments.len(), heads.iter().map(|(layout, _)| layout))?;
  let partitions = match method {
    ReconstructionMethod::Fitch => {
      let inputs = izip!(inheritances, inputs)
        .map(|(inheritance, (_, alphabet, nodes))| (inheritance, alphabet, nodes))
        .collect();
      reconstruct_fitch(graph, inputs, options.impute, cancel, stages, log)?
    },
    ReconstructionMethod::Marginal(representation) => {
      let reconstructions = build_alignment_partitions(
        graph,
        representation,
        &alignments,
        &heads,
        izip!(inheritances, inputs).collect(),
        &share_groups,
        branch_lengths,
        cancel,
        stages,
        log,
      )?;
      let reconstructions = estimate_fitted_models(reconstructions, &heads, graph, branch_lengths, cancel, log)?;
      reconstructions
        .into_iter()
        .map(|reconstruction| {
          checkpoint(cancel, stages, "Marginal reconstruction", 0.4)?;
          reconstruct_marginal(graph, reconstruction, branch_lengths, options, rng, cancel, stages, log)
        })
        .collect::<Result<Vec<_>, Report>>()?
    },
  };
  Ok(
    izip!(heads, partitions)
      .map(|((layout, model), partition)| ReconstructedPartition {
        layout,
        model_name: model.name(),
        given_rate: !ANCESTRAL_RATE_RULE.estimates(&model),
        partition,
      })
      .collect(),
  )
}

pub(crate) struct ReconstructedPartition {
  pub(crate) layout: PartitionLayout,
  pub(crate) model_name: GtrModelName,
  pub(crate) given_rate: bool,
  pub(crate) partition: AncestralPartition,
}

#[expect(
  clippy::too_many_arguments,
  reason = "the partition inputs come from the command and the cancellation, stage and log sinks are run services of the caller; no type holds both groups"
)]
fn build_alignment_partitions(
  graph: &Graph,
  representation: Representation,
  alignments: &[AlignmentInfo],
  heads: &[(PartitionLayout, GtrModel)],
  inputs: Vec<(Inheritance, (NonZeroUsize, Alphabet, NodeMap<NodeSeqInput>))>,
  share_groups: &[ShareGroup],
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<Vec<MarginalReconstruction>, Report> {
  checkpoint(cancel, stages, "Inferring GTR model", 0.2)?;
  if heads.len() > 1 {
    for (layout, _) in heads {
      progress_info!(
        log,
        "{}: alignment '{}'",
        capitalized_label(layout),
        alignments[layout.alignment - 1].path.display()
      );
    }
  }
  let inputs = izip!(heads, inputs)
    .map(
      |((_, model), (inheritance, (gamma_categories, alphabet, nodes)))| PartitionInput {
        model,
        rate: ANCESTRAL_RATE_RULE,
        gamma_categories,
        inheritance,
        alphabet,
        nodes,
      },
    )
    .collect_vec();
  Ok(
    izip!(
      heads,
      build_marginal_partitions(representation, inputs, share_groups, graph, branch_lengths, cancel, log)?
    )
    .map(|((layout, _), reconstruction)| {
      reconstruction
        .with_layout(layout.clone())
        .with_total_length(alignments[layout.alignment - 1].length)
    })
    .collect(),
  )
}

fn estimate_fitted_models(
  reconstructions: Vec<MarginalReconstruction>,
  heads: &[(PartitionLayout, GtrModel)],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<Vec<MarginalReconstruction>, Report> {
  let (given, fitted): (Vec<_>, Vec<_>) =
    izip!(0.., heads, reconstructions).partition(|(_, (_, model), _)| model.is_given());
  let estimated = fitted
    .iter()
    .map(|(_, (_, model), _)| ANCESTRAL_RATE_RULE.estimates(model))
    .collect_vec();
  let labels = fitted
    .iter()
    .map(|(_, (layout, _), _)| capitalized_label(layout))
    .collect_vec();
  let (indices, fitted): (Vec<usize>, Vec<_>) = fitted
    .into_iter()
    .map(|(index, _, reconstruction)| (index, reconstruction))
    .unzip();
  let fitted = estimate_rates_and_shapes(fitted, &estimated, &labels, graph, branch_lengths, cancel, log)?;
  Ok(
    izip!(indices, fitted)
      .chain(
        given
          .into_iter()
          .map(|(index, _, reconstruction)| (index, reconstruction)),
      )
      .sorted_by_key(|(index, _)| *index)
      .map(|(_, reconstruction)| reconstruction)
      .collect(),
  )
}

fn capitalized_label(layout: &PartitionLayout) -> String {
  match &layout.name {
    Some(name) => format!("Partition {} '{name}'", layout.number),
    None => format!("Partition {}", layout.number),
  }
}

#[expect(
  clippy::too_many_arguments,
  reason = "the partition inputs come from the command and the random generator, cancellation, stage and log sinks are run services of the caller; no type holds both groups"
)]
pub(crate) fn reconstruct_partition(
  graph: &Graph,
  method: ReconstructionMethod,
  label: &str,
  model: &GtrModel,
  rate: RateRule,
  alphabet: Alphabet,
  node_inputs: NodeMap<NodeSeqInput>,
  branch_lengths: &EdgeMap<f64>,
  options: &ReconstructionOptions,
  rng: &mut dyn Rng,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<AncestralPartition, Report> {
  match method {
    ReconstructionMethod::Fitch => reconstruct_fitch(
      graph,
      vec![(Inheritance::ALL, alphabet, node_inputs)],
      options.impute,
      cancel,
      stages,
      log,
    )?
    .pop()
    .ok_or_else(|| make_internal_report!("Fitch reconstruction lost its partition")),
    ReconstructionMethod::Marginal(representation) => {
      checkpoint(cancel, stages, "Inferring GTR model", 0.2)?;
      let reconstruction = build_marginal_partition(
        representation,
        model,
        rate,
        NO_RATE_VARIATION,
        graph,
        alphabet,
        node_inputs,
        branch_lengths,
        cancel,
        log,
      )?;
      let reconstruction = estimate_rates_and_shapes(
        vec![reconstruction],
        &[rate.estimates(model)],
        &[label.to_owned()],
        graph,
        branch_lengths,
        cancel,
        log,
      )?
      .pop()
      .ok_or_else(|| make_internal_report!("The rate estimation of one partition returned no reconstruction"))?;
      checkpoint(cancel, stages, "Marginal reconstruction", 0.4)?;
      reconstruct_marginal(graph, reconstruction, branch_lengths, options, rng, cancel, stages, log)
    },
  }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum ReconstructionMethod {
  Fitch,
  Marginal(Representation),
}

fn reconstruct_fitch(
  graph: &Graph,
  inputs: Vec<(Inheritance, Alphabet, NodeMap<NodeSeqInput>)>,
  impute: bool,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<Vec<AncestralPartition>, Report> {
  checkpoint(cancel, stages, "Fitch parsimony", 0.3)?;
  let mut partitions = inputs
    .into_iter()
    .map(|(inheritance, alphabet, node_inputs)| {
      create_inherited_fitch_partition(graph, inheritance, alphabet, node_inputs, cancel)
    })
    .collect::<Result<Vec<_>, Report>>()?;

  if impute {
    progress_warn!(
      log,
      "--impute-missing-data has no effect with --method-anc=parsimony: Fitch parsimony produces no \
       posterior profile to impute missing tip states from. Leaf states are emitted as observed."
    );
  }

  ancestral_reconstruction_fitch(graph, &mut partitions)?;
  Ok(partitions.into_iter().map(AncestralPartition::Fitch).collect())
}

#[expect(
  clippy::too_many_arguments,
  reason = "the partition inputs come from the command and the random generator, cancellation, stage and log sinks are run services of the caller; no type holds both groups"
)]
pub(crate) fn reconstruct_marginal(
  graph: &Graph,
  reconstruction: MarginalReconstruction,
  branch_lengths: &EdgeMap<f64>,
  options: &ReconstructionOptions,
  rng: &mut dyn Rng,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<AncestralPartition, Report> {
  let reconstruction = fit_reconstruction(reconstruction, graph, branch_lengths, options.impute, cancel)?;
  checkpoint(cancel, stages, "Reconstructing sequences", 0.6)?;
  let sampled = reconstruction.sample_sequences(graph, options.sample_mode, rng)?;
  Ok(AncestralPartition::Marginal {
    reconstruction,
    sampled,
    impute: options.impute,
  })
}

pub(crate) struct ReconstructionOptions {
  pub(crate) impute: bool,
  pub(crate) sample_mode: SampleMode,
}

impl ReconstructionOptions {
  pub(crate) const fn new(impute: bool, sample_mode: SampleMode) -> Self {
    Self { impute, sample_mode }
  }
}

fn fit_reconstruction(
  reconstruction: MarginalReconstruction,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  impute: bool,
  cancel: &dyn Cancel,
) -> Result<MarginalReconstruction, Report> {
  Ok(match reconstruction {
    MarginalReconstruction::Sparse(sparse) => MarginalReconstruction::Sparse(
      sparse
        .with_imputation(impute)
        .marginal_update(graph, branch_lengths, cancel)?
        .0,
    ),
    MarginalReconstruction::Dense(dense) => {
      MarginalReconstruction::Dense(dense.marginal_update(graph, branch_lengths, cancel)?.0)
    },
  })
}

fn checkpoint(cancel: &dyn Cancel, stages: &dyn StageSink, stage: &str, fraction: f64) -> Result<(), Report> {
  cancel.check()?;
  stages.report(stage, fraction, "");
  Ok(())
}
