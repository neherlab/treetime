use crate::check_inputs::{BuildTreeRole, CommandInput, InputNeed};
use app_commands::command::AppCommand;
use app_commands::config::load::merge_value;
use app_commands::input_kind::InputKind;
use deser::{Deserialize, Serialize};
use eyre::Report;
use schemars::JsonSchema;
use serde_json::{Map, Value};
use strum_macros::{Display, EnumIter, IntoStaticStr};
use treetime_utils::make_error;

/// Analysis command that the web app runs. `homoplasy` and `mugration` run only in the command-line tool.
#[derive(
  Clone,
  Copy,
  Debug,
  PartialEq,
  Eq,
  PartialOrd,
  Ord,
  Hash,
  JsonSchema,
  Display,
  EnumIter,
  IntoStaticStr,
  Serialize,
  Deserialize,
)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[strum(serialize_all = "kebab-case")]
pub enum WebCommand {
  Timetree,
  Clock,
  Ancestral,
  Optimize,
  Prune,
  Build,
}

impl WebCommand {
  pub fn inputs(self) -> &'static [CommandInput] {
    const TREE: CommandInput = CommandInput::new(InputKind::Tree, InputNeed::Required);
    const METADATA: CommandInput = CommandInput::new(InputKind::Metadata, InputNeed::Required);
    const ALIGNMENT: CommandInput = CommandInput::new(InputKind::Alignment, InputNeed::Required);
    const ALIGNMENT_RECOMMENDED: CommandInput = CommandInput::new(InputKind::Alignment, InputNeed::Recommended);
    const ALIGNMENT_OPTIONAL: CommandInput = CommandInput::new(InputKind::Alignment, InputNeed::Optional);
    const ANNOTATION: CommandInput = CommandInput::new(InputKind::Annotation, InputNeed::Optional);
    const BUILT_TREE: CommandInput = TREE.with_build_tree_role(BuildTreeRole::Built);
    const BUILD_ALIGNMENT: CommandInput = ALIGNMENT.with_build_tree_role(BuildTreeRole::Source);
    const BUILD_ALIGNMENT_RECOMMENDED: CommandInput = ALIGNMENT_RECOMMENDED.with_build_tree_role(BuildTreeRole::Source);
    match self {
      Self::Timetree => &[BUILT_TREE, METADATA, BUILD_ALIGNMENT_RECOMMENDED, ANNOTATION],
      Self::Clock => &[TREE, METADATA],
      Self::Ancestral | Self::Optimize => &[BUILT_TREE, BUILD_ALIGNMENT, ANNOTATION],
      Self::Prune => &[TREE, ALIGNMENT_OPTIONAL],
      Self::Build => &[ALIGNMENT],
    }
  }

  pub const fn uses_dates(self) -> bool {
    matches!(self, Self::Timetree | Self::Clock)
  }

  pub const fn reroots_by_default(self) -> bool {
    matches!(self, Self::Timetree | Self::Clock)
  }

  pub const fn title(self) -> &'static str {
    match self {
      Self::Timetree => "Time tree",
      Self::Clock => "Clock signal",
      Self::Ancestral => "Ancestral sequences",
      Self::Optimize => "Optimize tree",
      Self::Prune => "Prune tree",
      Self::Build => "Build tree",
    }
  }

  pub const fn description(self) -> &'static str {
    match self {
      Self::Timetree => "Infer a time tree and estimate the clock rate from sampling dates.",
      Self::Clock => "Infer the clock rate, assess the temporal signal and flag outliers using root-to-tip regression.",
      Self::Ancestral => "Infer ancestral sequences and mutations on each branch.",
      Self::Optimize => "Optimize branch lengths and local topology improvements.",
      Self::Prune => "Collapse short branches and remove listed samples.",
      Self::Build => "Build a tree from the alignment.",
    }
  }

  pub const fn main_settings(self) -> &'static [&'static str] {
    match self {
      Self::Timetree => &[
        "clock_rate",
        "clock_std_dev",
        "confidence",
        "coalescent",
        "n_skyline",
        "skyline_stiffness",
        "reroot",
        "outgroup",
        "keep_root",
        "clock_filter",
        "keep_polytomies",
        "model",
        "model_params",
        "max_iter",
      ],
      Self::Clock => &[
        "reroot",
        "outgroup",
        "keep_root",
        "clock_filter",
        "allow_negative_rate",
        "metadata_id_columns",
      ],
      Self::Ancestral => &[
        "method_anc",
        "model",
        "model_params",
        "gap_fill",
        "reconstruct_tip_states",
      ],
      Self::Optimize => &[
        "reroot",
        "outgroup",
        "keep_root",
        "divergence_units",
        "no_indels",
        "no_merge_shared_mutations",
        "no_collapse_short_branches",
        "no_hoist_reversions",
        "max_iter",
      ],
      Self::Prune => &["collapse_short", "collapse_empty", "merge_shared_mutations", "remove"],
      Self::Build => &["tree_builder", "tree_builder_params", "gap_fill"],
    }
  }

  pub fn config_over_defaults(self, settings: &Value) -> Result<Map<String, Value>, Report> {
    let mut config = Value::Object(AppCommand::from(self).default_config()?);
    if settings.is_object() {
      merge_value(&mut config, settings);
    }
    match config {
      Value::Object(config) => Ok(config),
      _ => make_error!("a command configuration must be a mapping of settings"),
    }
  }
}

impl From<WebCommand> for AppCommand {
  fn from(command: WebCommand) -> Self {
    match command {
      WebCommand::Timetree => Self::Timetree,
      WebCommand::Clock => Self::Clock,
      WebCommand::Ancestral => Self::Ancestral,
      WebCommand::Optimize => Self::Optimize,
      WebCommand::Prune => Self::Prune,
      WebCommand::Build => Self::Build,
    }
  }
}

impl TryFrom<AppCommand> for WebCommand {
  type Error = Report;

  fn try_from(command: AppCommand) -> Result<Self, Report> {
    match command {
      AppCommand::Timetree => Ok(Self::Timetree),
      AppCommand::Clock => Ok(Self::Clock),
      AppCommand::Ancestral => Ok(Self::Ancestral),
      AppCommand::Optimize => Ok(Self::Optimize),
      AppCommand::Prune => Ok(Self::Prune),
      AppCommand::Build => Ok(Self::Build),
      AppCommand::Homoplasy | AppCommand::Mugration => {
        make_error!("the command `{command}` is available in the command-line tool only")
      },
    }
  }
}
