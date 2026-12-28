use crate::output_table::output_table;
use crate::run::INPUT_FOLDER_NAME;
use crate::web_command::WebCommand;
use app_commands::command::{AppCommand, CommandArgs, RawConfig, settings_map};
use app_commands::command_config::CommandConfig;
use app_commands::commands::ancestral::args::TreetimeAncestralArgsRaw;
use app_commands::commands::build::args::TreetimeBuildArgsRaw;
use app_commands::commands::clock::args::TreetimeClockArgsRaw;
use app_commands::commands::optimize::args::TreetimeOptimizeArgsRaw;
use app_commands::commands::prune::args::TreetimePruneArgsRaw;
use app_commands::commands::shared::output_args::RawOutputSettings;
use app_commands::commands::timetree::args::TreetimeTimetreeArgsRaw;
use app_commands::config::cli_rules::cli_rule_diagnostics;
use app_commands::config::input_paths::input_paths;
use app_commands::config::load::{check_command_config, invalid_setting_report, load_config_document, read_settings};
use app_commands::config::properties::PathRole;
use app_commands::config::schema::command_schema;
use app_commands::config::source::{ConfigSource, RawDiagnostic, render_and_bail};
use app_output::command_outputs::CommandKind;
use app_output::output_conditions::OutputSettings;
use app_output::output_format::FileFormat;
use app_output::output_plan::{OutputSelection, PathPlaceholder, ResolvedOutputs};
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use relative_path::{Component, RelativePath};
use schemars::JsonSchema;
use serde_json::{Map, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use strum::IntoEnumIterator;
use treetime::progress::{LogSink, StageSink};
use treetime_schema::skip_serializing_optionals;

pub const RUN_OUTPUT_DIR: &str = "out";

const OUTPUT_SELECTION_SETTING: &str = "output_selection";

const STANDARD_OUTPUT: &str = "-";

pub fn config_from_settings(command: WebCommand, settings: &Value) -> Result<CommandConfig, Report> {
  let settings = Value::Object(command.config_over_defaults(settings)?);
  AppCommand::from(command)
    .command_config(&settings)
    .wrap_err_with(|| format!("When reading the configuration of a `{command}` run"))
}

pub fn prepare_text(command: WebCommand, source_name: &str, text: &str) -> Result<PreparedCommand, Report> {
  let source = ConfigSource::new(source_name, text);
  match command {
    WebCommand::Timetree => prepare::<TreetimeTimetreeArgsRaw>(command, &source, text),
    WebCommand::Optimize => prepare::<TreetimeOptimizeArgsRaw>(command, &source, text),
    WebCommand::Prune => prepare::<TreetimePruneArgsRaw>(command, &source, text),
    WebCommand::Ancestral => prepare::<TreetimeAncestralArgsRaw>(command, &source, text),
    WebCommand::Clock => prepare::<TreetimeClockArgsRaw>(command, &source, text),
    WebCommand::Build => prepare::<TreetimeBuildArgsRaw>(command, &source, text),
  }
}

pub struct PreparedCommand {
  pub config: Map<String, Value>,
  pub args: CommandArgs,
}

pub fn run_command(
  args: &CommandArgs,
  folder: &Path,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<CommandOutcome, Report> {
  args.execute(stages, log)?;
  Ok(CommandOutcome {
    output_files: written_files(&args.resolve_outputs()?, args.alignments(), folder)?,
  })
}

/// Result of a command that ran to completion.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct CommandOutcome {
  /// Files of the command's output plan that exist after the run, sorted by path.
  pub output_files: Vec<OutputFile>,
}

pub fn written_files(
  outputs: &ResolvedOutputs,
  alignments: &[PathBuf],
  folder: &Path,
) -> Result<Vec<OutputFile>, Report> {
  let alignments = alignments_by_path(outputs, alignments);
  let mut files = vec![];
  for (kind, paths) in outputs.paths_by_selection() {
    for planned in paths {
      let alignment = alignments.get(&planned);
      files.extend(existing_files(folder, &planned)?.into_iter().map(|path| {
        OutputFile {
          path: path
            .strip_prefix(folder)
            .map_or_else(|_| path.clone(), Path::to_path_buf),
          kind,
          description: kind.description().to_owned(),
          alignment: alignment.cloned(),
        }
      }));
    }
  }
  Ok(files.into_iter().sorted().dedup_by(|a, b| a.path == b.path).collect())
}

/// One file a command wrote.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct OutputFile {
  /// Path of the file, relative to the working folder of the run.
  pub path: PathBuf,
  /// Output selection that produced the file.
  pub kind: OutputSelection,
  /// What the file holds.
  pub description: String,
  /// Alignment file the output belongs to, for an output written once per alignment file.
  pub alignment: Option<OutputAlignment>,
}

/// The alignment file of an output written once per alignment file.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, JsonSchema, Serialize, Deserialize)]
pub struct OutputAlignment {
  /// Alignment number: the position of the file in the alignment setting, starting at 1.
  pub number: usize,
  /// Path of the alignment file.
  pub path: PathBuf,
}

fn prepare<R: WebConfig>(command: WebCommand, source: &ConfigSource, text: &str) -> Result<PreparedCommand, Report> {
  let schema = command_schema::<R>();
  let merged = load_config_document::<R>(source, text, None)?;
  check_command_config(source, &merged, &schema)?;
  let mut raw: R = read_settings(&merged).map_err(|report| invalid_setting_report(source, report))?;
  let added = raw.add_outputs(output_table(command).required);
  let config = settings_map(&raw)?;
  render_and_bail(
    source,
    "invalid configuration",
    output_path_diagnostics(schema.as_value(), &config)?,
  )?;
  render_and_bail(
    source,
    "invalid configuration",
    cli_rule_diagnostics(AppCommand::from(command), &config)?,
  )?;
  added?;
  render_and_bail(
    source,
    "invalid configuration",
    undrawn_output_diagnostics(&raw, &config)?,
  )?;
  Ok(PreparedCommand {
    config,
    args: R::wrap(R::Args::try_from(raw)?),
  })
}

trait WebConfig: RawConfig {
  fn add_outputs(&mut self, required: &[OutputSelection]) -> Result<(), Report>;
}

macro_rules! impl_web_config {
  ($raw:ty, $kind:ident) => {
    impl WebConfig for $raw {
      fn add_outputs(&mut self, required: &[OutputSelection]) -> Result<(), Report> {
        let chosen = self.output_selection.output_selection.clone();
        if self.output.output_all.is_none() && (!chosen.is_empty() || !names_output_files(self)?) {
          self.output.output_all = Some(PathBuf::from(RUN_OUTPUT_DIR));
        }
        let missing = missing_outputs(self, required)?;
        let selection = if self.output.output_all.is_some() {
          if missing.is_empty() && !chosen.is_empty() {
            return Ok(());
          }
          with_outputs(CommandKind::$kind, self.output_settings(), &chosen, &missing)
        } else {
          if missing.is_empty() {
            return Ok(());
          }
          self.output.output_all = Some(PathBuf::from(RUN_OUTPUT_DIR));
          selections_of(&missing)
        };
        self.output_selection.output_selection = selection;
        Ok(())
      }
    }
  };
}

impl_web_config!(TreetimeTimetreeArgsRaw, Timetree);
impl_web_config!(TreetimeOptimizeArgsRaw, Optimize);
impl_web_config!(TreetimePruneArgsRaw, Prune);
impl_web_config!(TreetimeAncestralArgsRaw, Ancestral);
impl_web_config!(TreetimeClockArgsRaw, Clock);
impl_web_config!(TreetimeBuildArgsRaw, Build);

fn names_output_files<R: RawConfig>(raw: &R) -> Result<bool, Report> {
  let config = settings_map(raw)?;
  Ok(OutputSelection::iter().any(|selection| {
    config
      .get(&selection.setting_key())
      .is_some_and(|value| !value.is_null())
  }))
}

fn missing_outputs<R: RawConfig>(raw: &R, required: &[OutputSelection]) -> Result<Vec<OutputSelection>, Report> {
  let written = planned_outputs(raw)?;
  Ok(
    required
      .iter()
      .filter(|selection| !written.contains(selection))
      .copied()
      .collect(),
  )
}

fn planned_outputs<R: RawConfig>(raw: &R) -> Result<BTreeSet<OutputSelection>, Report> {
  let args = R::wrap(R::Args::try_from(raw.clone())?);
  Ok(args.resolve_outputs()?.paths_by_selection().into_keys().collect())
}

fn with_outputs<S: Copy + PartialEq + Into<OutputSelection> + IntoEnumIterator>(
  command: CommandKind,
  settings: OutputSettings,
  chosen: &[S],
  missing: &[OutputSelection],
) -> Vec<S> {
  let chosen = if chosen.is_empty() {
    let defaults = command.default_outputs(settings);
    S::iter()
      .filter(|selection| {
        let selection = (*selection).into();
        defaults.contains(&selection) && module_draws(selection)
      })
      .collect_vec()
  } else {
    chosen.to_vec()
  };
  let added = selections_of::<S>(missing)
    .into_iter()
    .filter(|selection| !chosen.contains(selection))
    .collect_vec();
  [chosen, added].concat()
}

fn selections_of<S: Copy + Into<OutputSelection> + IntoEnumIterator>(outputs: &[OutputSelection]) -> Vec<S> {
  outputs
    .iter()
    .filter_map(|output| S::iter().find(|selection| (*selection).into() == *output))
    .collect()
}

fn undrawn_output_diagnostics<R: RawConfig>(
  raw: &R,
  config: &Map<String, Value>,
) -> Result<Vec<RawDiagnostic>, Report> {
  Ok(
    planned_outputs(raw)?
      .into_iter()
      .filter(|selection| !module_draws(*selection))
      .map(|selection| {
        let file_setting = selection.setting_key();
        let setting = if config.contains_key(&file_setting) {
          file_setting
        } else {
          OUTPUT_SELECTION_SETTING.to_owned()
        };
        RawDiagnostic::builder(
          "config::output-undrawn",
          format!(
            "the web app draws no charts, so it cannot write the output of {}",
            selection.flag_name()
          ),
        )
        .at(format!("/{setting}"))
        .help("leave this output out of the run; `treetime` on the command line draws it")
        .build()
      })
      .collect(),
  )
}

fn module_draws(selection: OutputSelection) -> bool {
  selection.file_format() != FileFormat::Chart
}

fn output_path_diagnostics(schema: &Value, config: &Map<String, Value>) -> Result<Vec<RawDiagnostic>, Report> {
  Ok(
    input_paths(schema, config)?
      .into_iter()
      .filter(|path| path.place.role == PathRole::Output)
      .filter_map(|path| {
        let problem = output_path_problem(&path.path)?;
        Some(
          RawDiagnostic::builder(
            "config::output-path",
            format!("the output path '{}' {problem}", path.path),
          )
          .at(path.place.pointer)
          .help("use a path inside the working folder of the run, such as `out/tree.nwk`")
          .build(),
        )
      })
      .collect(),
  )
}

fn output_path_problem(path: &str) -> Option<&'static str> {
  if path == STANDARD_OUTPUT {
    return Some("writes to standard output, which the web app does not keep");
  }
  if Path::new(path).has_root() {
    return Some("is absolute; the web app keeps only the files of the working folder of the run");
  }
  match RelativePath::new(path).normalize().components().next() {
    Some(Component::ParentDir) => {
      Some("leaves the working folder of the run, whose files are the only outputs the web app keeps")
    },
    Some(Component::Normal(INPUT_FOLDER_NAME)) => {
      Some("is in the folder of the input files of the run, where the run cannot write")
    },
    _ => None,
  }
}

fn alignments_by_path(outputs: &ResolvedOutputs, alignments: &[PathBuf]) -> BTreeMap<PathBuf, OutputAlignment> {
  alignments
    .iter()
    .zip(outputs.alignments())
    .flat_map(|(path, number)| {
      let alignment = OutputAlignment {
        number,
        path: path.clone(),
      };
      let trees = outputs.alignment_tree_outputs(number).into_values();
      let files = OutputSelection::iter()
        .filter_map(move |selection| outputs.alignment_path(selection, number).map(Path::to_path_buf));
      trees.chain(files).map(move |path| (path, alignment.clone()))
    })
    .collect()
}

fn existing_files(folder: &Path, planned: &Path) -> Result<Vec<PathBuf>, Report> {
  let name = planned
    .file_name()
    .map(|name| name.to_string_lossy().into_owned())
    .unwrap_or_default();
  let Some((prefix, suffix)) = PathPlaceholder::Cds
    .tokens()
    .iter()
    .find_map(|placeholder| name.split_once(placeholder))
  else {
    return Ok(if folder.join(planned).is_file() {
      vec![planned.to_path_buf()]
    } else {
      vec![]
    });
  };
  let parent = planned.parent().unwrap_or_else(|| Path::new(""));
  let dir = folder.join(parent);
  if !dir.is_dir() {
    return Ok(vec![]);
  }
  let mut files = vec![];
  for entry in fs::read_dir(&dir).wrap_err_with(|| format!("When listing the outputs in '{}'", dir.display()))? {
    let entry = entry.wrap_err_with(|| format!("When listing the outputs in '{}'", dir.display()))?;
    let file = entry.file_name().to_string_lossy().into_owned();
    let matches = file.len() > prefix.len() + suffix.len() && file.starts_with(prefix) && file.ends_with(suffix);
    if matches && entry.path().is_file() {
      files.push(parent.join(file));
    }
  }
  Ok(files)
}
