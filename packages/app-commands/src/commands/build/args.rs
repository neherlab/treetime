use crate::command::AppCommand;
use crate::commands::shared::alignment::{
  AlignmentArgs, AlignmentList, alignment_item_paths, check_required_alignment_paths,
};
use crate::commands::shared::alphabet::AlphabetArgs;
use crate::commands::shared::config::ConfigArgs;
use crate::commands::shared::gap_fill::GapFillArgs;
use crate::commands::shared::jobs::JobsArgs;
use crate::commands::shared::output_args::{BuildOutputSelectionArgs, OutputCoreArgs, OutputRequest, selected_outputs};
use crate::commands::shared::seed::SeedArgs;
use crate::commands::shared::tree_builder::TreeBuilderArgs;
#[cfg(feature = "clap")]
use crate::commands::shared::value_names::value_name_from_hint;
use app_output::command_outputs::CommandKind;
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
      tree_builder,
      seed_args: SeedArgs { seed },
      output,
      output_selection: BuildOutputSelectionArgs { output_selection },
      jobs_args: _,
    } = raw;
    let alignments = AlignmentList {
      setting: "alignment",
      items: alignment,
    };
    let alignment = alignment_item_paths(AppCommand::Build, &alignments, false, alphabet.map(Into::into))?;
    check_required_alignment_paths(&alignment)?;
    let method = tree_builder.method_args()?;
    Ok(Self {
      outputs: OutputRequest::new(
        CommandKind::Build,
        output,
        selected_outputs(&output_selection),
        alignment.len(),
        vec![],
      ),
      alignments: alignment,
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
  pub seed_args: SeedArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(skip)]
  #[deser(skip)]
  pub jobs_args: JobsArgs,
}
