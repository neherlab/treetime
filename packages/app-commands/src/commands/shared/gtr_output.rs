use app_output::output_plan::{OutputSelection, ResolvedOutputs, output_unavailable};
#[cfg(feature = "clap")]
use clap::ValueHint;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::Itertools;
use schemars::JsonSchema;
use std::path::PathBuf;
use treetime::gtr::get_gtr::{
  AlignmentModel, BranchLengthUnit, ClockOutput, GammaOutput, GtrModelName, GtrOutput, ModelEntry, ModelOutput,
  SequenceModel, ShareGroupOutput, TraitModel, model_states,
};
use treetime::gtr::gtr::GTR;
use treetime::partition::result::{AlignmentResult, PartitionResult};
use treetime::partition::share::ShareGroup;
use treetime::progress::LogSink;
use treetime_schema::{schema_defaults, skip_serializing_optionals};
use treetime_utils::io::json::{JsonPretty, json_write_file};
use treetime_utils::{make_internal_error, make_internal_report};

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct GtrOutputArgs {
  /// Path to output the fitted substitution models as JSON.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, value_hint = ValueHint::FilePath, help_heading = "Output"))]
  #[schemars(extend("x-path" = "output"))]
  pub output_model: Option<PathBuf>,
}

pub(crate) fn write_gtr_output(
  resolved: &ResolvedOutputs,
  document: &ModelOutput,
  missing_reason: &str,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let Some(file) = resolved.non_tree_outputs.get(&OutputSelection::Model) else {
    return Ok(());
  };
  if document.models.is_empty() {
    return output_unavailable(OutputSelection::Model, file, missing_reason, log);
  }
  json_write_file(&file.path, document, JsonPretty(true))
}

pub(crate) fn partition_models(
  partitions: &[PartitionResult],
  alignments: &[AlignmentResult],
  branch_length_unit: BranchLengthUnit,
  clock: Option<ClockOutput>,
  share_groups: &[ShareGroup],
) -> Result<ModelOutput, Report> {
  let models = partitions
    .iter()
    .filter_map(|partition| Some((partition, partition.model.as_ref()?)))
    .map(|(partition, partition_model)| {
      let gtr = partition_model.gtr();
      let Some(alignment) = alignments
        .iter()
        .find(|alignment| alignment.number == partition.alignment)
      else {
        return make_internal_error!(
          "Partition {} belongs to alignment {}, which the run did not return",
          partition.number,
          partition.alignment
        );
      };
      let model = GtrOutput::builder().gtr(gtr).model_name(partition.model_name).build();
      Ok(ModelEntry::Sequence(SequenceModel {
        partition: partition.number,
        name: partition.name.clone(),
        alignment: alignment.number,
        sites: partition.sites,
        site_ranges: partition.site_ranges.clone(),
        states: model_states(&alignment.alphabet, gtr)?,
        model,
        gamma: GammaOutput::new(partition_model.gamma()),
      }))
    })
    .try_collect()?;
  let alignments = alignments
    .iter()
    .map(|alignment| AlignmentModel {
      alignment: alignment.number,
      path: alignment.path.clone(),
      sites: alignment.length,
      indel_rate: alignment.indel_rate,
    })
    .collect();
  let shared_params = share_groups
    .iter()
    .map(|group| share_group_output(group, partitions))
    .try_collect()?;
  Ok(ModelOutput {
    branch_length_unit: Some(branch_length_unit),
    clock,
    alignments,
    models,
    shared_params: Some(shared_params),
  })
}

fn share_group_output(group: &ShareGroup, partitions: &[PartitionResult]) -> Result<ShareGroupOutput, Report> {
  let partitions = group
    .members
    .iter()
    .map(|&member| {
      partitions.get(member).map(|partition| partition.number).ok_or_else(|| {
        make_internal_report!(
          "A share group holds partition index {member}, but the run returned {} partitions",
          partitions.len()
        )
      })
    })
    .try_collect()?;
  Ok(ShareGroupOutput {
    partitions,
    params: group.params.params(),
  })
}

pub(crate) fn trait_model(gtr: &GTR, attribute: &str, states: Vec<String>) -> ModelOutput {
  ModelOutput {
    branch_length_unit: None,
    clock: None,
    alignments: vec![],
    models: vec![ModelEntry::Trait(TraitModel {
      attribute: attribute.to_owned(),
      states,
      model: GtrOutput::builder().gtr(gtr).model_name(GtrModelName::Infer).build(),
    })],
    shared_params: None,
  }
}
