use crate::command::AppCommand;
use crate::commands::shared::alignment::{
  AlignmentArgs, AlignmentList, alignment_item_paths, check_required_alignment_paths,
};
use crate::commands::shared::alphabet::AlphabetArgs;
use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::config::ConfigArgs;
use crate::commands::shared::gap_fill::GapFillArgs;
use crate::commands::shared::jobs::JobsArgs;
use crate::commands::shared::model::ModelArgs;
use crate::commands::shared::output_args::{
  BuildOutputSelectionArgs, OutputCoreArgs, OutputRequest, TreeOutputPaths, selected_outputs,
};
use crate::commands::shared::partition::{PartitionItem, partition_items};
use crate::commands::shared::partition_output::PartitionLayoutOutputArgs;
use crate::commands::shared::seed::SeedArgs;
use crate::commands::shared::site_model::{SiteModel, SiteModelArgs, site_model};
use crate::commands::shared::tree_builder::TreeBuilderArgs;
#[cfg(feature = "clap")]
use crate::commands::shared::value_names::value_name_from_hint;
use app_output::command_outputs::CommandKind;
use app_output::output_conditions::OutputSettings;
use app_output::output_plan::OutputSelection;
use deser::{Deserialize, Serialize};
use eyre::Report;
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::path::PathBuf;
use treetime::alphabet::alphabet::AlphabetName;
use treetime::build::method::MethodArgs;
use treetime::seq::gap_fill::GapFill;
use treetime_schema::{schema_defaults, skip_serializing_optionals};

pub const BUILD_ABOUT: &str = "Build a tree from an alignment";

#[derive(Debug, Clone)]
pub struct TreetimeBuildArgs {
  pub(crate) alignments: Vec<PathBuf>,
  pub(crate) items: Vec<PartitionItem>,
  pub(crate) site_model: SiteModel,
  pub(crate) alphabet: AlphabetName,
  pub(crate) gap_fill: GapFill,
  pub(crate) method: MethodArgs,
  pub(crate) seed: Option<u64>,
  pub(crate) outputs: OutputRequest,
}

impl TreetimeBuildArgs {
  pub fn alignments(&self) -> &[PathBuf] {
    &self.alignments
  }
}

impl TryFrom<TreetimeBuildArgsRaw> for TreetimeBuildArgs {
  type Error = Report;

  #[deny(unused_variables)]
  #[expect(
    clippy::unneeded_field_pattern,
    reason = "the CLI reads its own settings before the conversion, and `..` would hide every setting that no run reads"
  )]
  fn try_from(raw: TreetimeBuildArgsRaw) -> Result<Self, Report> {
    let TreetimeBuildArgsRaw {
      config_args: _,
      alignment: AlignmentArgs { alignment },
      alphabet_args: AlphabetArgs { alphabet },
      gap_fill_args: GapFillArgs { gap_fill },
      site_model_args,
      tree_builder,
      seed_args: SeedArgs { seed },
      output:
        OutputCoreArgs {
          output_all,
          newick_annotations,
          branch_length_digits,
          output_tree_nwk,
          output_tree_nexus,
          output_tree_auspice,
          output_tree_mat_pb,
          output_tree_mat_json,
          output_tree_graph_json,
          output_tree_dot,
        },
      output_selection: BuildOutputSelectionArgs { output_selection },
      partition_layout_output: PartitionLayoutOutputArgs { output_partitions },
      jobs_args: _,
    } = raw;
    let alignments = AlignmentList {
      setting: "alignment",
      items: alignment,
    };
    let alignment = alignment_item_paths(AppCommand::Build, &alignments, false, alphabet.map(Into::into))?;
    check_required_alignment_paths(&alignment)?;
    let items = partition_items(&alignments.items, &ModelArgs::default())?;
    if alignment.len() > 1 && items.iter().any(|item| item.rules.is_some()) {
      return Err(argument_error(
        &["alignment"],
        "`build` reads `partitions` only on a single --alignment file",
      ));
    }
    let method = tree_builder.method_args()?;
    if alignment.len() > 1
      && matches!(
        &method,
        MethodArgs::NativeParsimony(args) if args.hypervariable_partition == Some(true)
      )
    {
      return Err(argument_error(
        &["tree_builder_params", "alignment"],
        "`tree_builder_params.native-parsimony.hypervariable_partition` applies only to a single --alignment file",
      ));
    }
    let site_model = site_model(&site_model_args)?;
    Ok(Self {
      outputs: OutputRequest {
        command: CommandKind::Build,
        alignment_count: alignment.len(),
        settings: OutputSettings::default(),
        output_all,
        newick_annotations,
        branch_length_digits,
        selection: selected_outputs(&output_selection),
        tree_paths: TreeOutputPaths {
          nwk: output_tree_nwk,
          nexus: output_tree_nexus,
          divergence_nwk: None,
          divergence_nexus: None,
          auspice: output_tree_auspice,
          mat_pb: output_tree_mat_pb,
          mat_json: output_tree_mat_json,
          graph_json: output_tree_graph_json,
          dot: output_tree_dot,
        },
        file_paths: vec![(OutputSelection::Partitions, output_partitions)],
      },
      alignments: alignment,
      items,
      site_model,
      alphabet: alphabet.map(Into::into).unwrap_or_default(),
      gap_fill: gap_fill.into(),
      method,
      seed,
    })
  }
}

#[derive(Debug, Clone, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Parser))]
#[cfg_attr(feature = "clap", command(mut_args(value_name_from_hint)))]
#[schemars(rename = "BuildConfig", description = BUILD_ABOUT)]
pub struct TreetimeBuildArgsRaw {
  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(skip)]
  #[deser(skip)]
  pub config_args: ConfigArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub alignment: AlignmentArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub alphabet_args: AlphabetArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub site_model_args: SiteModelArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub tree_builder: TreeBuilderArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub gap_fill_args: GapFillArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub output: OutputCoreArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub output_selection: BuildOutputSelectionArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub partition_layout_output: PartitionLayoutOutputArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub seed_args: SeedArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(skip)]
  #[deser(skip)]
  pub jobs_args: JobsArgs,
}
