use crate::command::{OutputFile, config_from_settings, written_files};
use crate::output_table::output_table;
use crate::results::tree::ResultTree;
use crate::web_command::WebCommand;
use crate::working_folder::in_working_folder;
use app_commands::command_config::CommandConfig;
use app_commands::json_value::SparseConfig;
use app_output::output_plan::OutputSelection;
use app_output::table_output::table_read_file;
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use schemars::JsonSchema;
use serde_json::Value;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use treetime::clock::clock_model::ClockModel;
use treetime::clock::rtt::ClockRegressionResult;
use treetime::gtr::get_gtr::ModelOutput;
use treetime::timetree::coalescent::CoalescentSegmentRow;
use treetime::timetree::convergence::metrics::ConvergenceMetrics;
use treetime_io::auspice_types::AuspiceTree;
use treetime_utils::io::json::json_read_file;
use util_augur_node_data_json::AugurNodeDataJsonRefine;

/// A finished run, with its output files in a folder.
#[derive(Clone, Debug, JsonSchema, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct FinishedRun {
  /// Command of the run.
  pub command: WebCommand,
  /// Effective configuration of the run, as the config check returned it.
  pub config: SparseConfig,
  /// Folder that holds the output files of the run, at their paths relative to the working folder of the run.
  pub folder: PathBuf,
}

pub fn run_files(run: &FinishedRun) -> Result<RunFiles, Report> {
  let config = config_from_settings(run.command, &Value::Object(run.config.0.clone()))?;
  let args = config.args()?;
  let output_files = written_files(&args.resolve_outputs()?, args.alignments(), &run.folder)
    .wrap_err_with(|| format!("When listing the output files of a `{}` run", run.command))?;
  Ok(RunFiles { config, output_files })
}

pub struct RunFiles {
  pub config: CommandConfig,
  pub output_files: Vec<OutputFile>,
}

pub fn read_auspice(folder: &Path, output_files: &[OutputFile]) -> Result<Option<AuspiceTree>, Report> {
  let Some(file) = shown_auspice(output_files) else {
    return Ok(None);
  };
  in_working_folder(folder, || json_read_file(&file.path))?.map(Some)
}

#[derive(Default)]
pub struct RunOutputs {
  pub auspice: Option<AuspiceTree>,
  pub tree: Option<ResultTree>,
  pub clock_model: Option<ClockModel>,
  pub clock_rows: Option<Vec<ClockRegressionResult>>,
  pub node_data: Option<AugurNodeDataJsonRefine>,
  pub gtr: Option<ModelOutput>,
  pub trace: Option<Vec<ConvergenceMetrics>>,
  pub coalescent: Option<Vec<CoalescentSegmentRow>>,
  pub problems: Vec<OutputProblem>,
}

impl RunOutputs {
  pub fn read(command: WebCommand, folder: &Path, output_files: &[OutputFile]) -> Self {
    let mut outputs = Self::default();
    let wanted: BTreeSet<OutputSelection> = output_table(command).read().collect();
    let auspice = shown_auspice(output_files);
    let read = output_files
      .iter()
      .filter(|file| wanted.contains(&file.kind) && (file.kind != OutputSelection::Auspice || Some(*file) == auspice))
      .collect_vec();
    if let Err(err) = in_working_folder(folder, || outputs.read_files(&read)) {
      outputs
        .problems
        .extend(read.iter().map(|file| OutputProblem::of(file, &err)));
    }
    outputs
  }

  fn read_files(&mut self, files: &[&OutputFile]) {
    for file in files {
      if let Err(err) = self.read_file(file.kind, &file.path) {
        self.problems.push(OutputProblem::of(file, &err));
      }
    }
  }

  fn read_file(&mut self, kind: OutputSelection, path: &Path) -> Result<(), Report> {
    match kind {
      OutputSelection::Auspice => {
        let auspice = json_read_file(path)?;
        self.tree = Some(ResultTree::from_auspice(&auspice)?);
        self.auspice = Some(auspice);
      },
      OutputSelection::ClockModel => self.clock_model = Some(json_read_file(path)?),
      OutputSelection::Rtt => self.clock_rows = Some(table_read_file(path)?),
      OutputSelection::NodeData => self.node_data = Some(json_read_file(path)?),
      OutputSelection::Model => self.gtr = Some(json_read_file(path)?),
      OutputSelection::Tracelog => self.trace = Some(table_read_file(path)?),
      OutputSelection::Coalescent => self.coalescent = Some(table_read_file(path)?),
      _ => {},
    }
    Ok(())
  }
}

pub fn shown_auspice(output_files: &[OutputFile]) -> Option<&OutputFile> {
  output_files
    .iter()
    .filter(|file| file.kind == OutputSelection::Auspice)
    .min_by_key(|file| file.alignment.as_ref().map_or(0, |alignment| alignment.number))
}

/// An output file of a run that could not be read.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct OutputProblem {
  /// Path of the file relative to the working folder of the run.
  pub path: String,
  /// Why the file could not be read.
  pub message: String,
}

impl OutputProblem {
  fn of(file: &OutputFile, err: &Report) -> Self {
    Self {
      path: file.path.to_string_lossy().into_owned(),
      message: format!("{err:#}"),
    }
  }
}
