use crate::command::{CommandOutcome, OutputFile, config_from_settings, run_command};
use crate::error::MissingInput;
use crate::events::{JobEvent, JobProgress};
use crate::web_command::WebCommand;
use app_commands::command::AppCommand;
use app_commands::config::input_paths::{InputPath, input_paths};
use app_commands::config::properties::PathRole;
use app_commands::config::resolve_paths::resolve_config_paths_where;
use app_commands::json_value::SparseConfig;
use deser::Deserialize;
use eyre::{Report, WrapErr};
use schemars::{JsonSchema, Schema};
use serde_json::Value;
use std::fs;
use std::path::{Path, PathBuf};
use treetime::cancel::NoopCancel;
use treetime_utils::make_error;

pub const RUN_FOLDER: &str = "/run";

pub const INPUT_FOLDER_NAME: &str = "inputs";

pub fn run_web_command(
  request: &RunRequest,
  folders: &RunFolders,
  emit: impl Fn(JobEvent) + Send + Sync,
) -> Result<CommandOutcome, Report> {
  let command = request.command;
  let schema = AppCommand::from(command).config_schema();
  let mut settings = Value::Object(command.config_over_defaults(&Value::Object(request.config.0.clone()))?);
  check_input_files(&schema, &settings, &folders.inputs)?;
  resolve_config_paths_where(&mut settings, schema.as_value(), &folders.inputs, |place| {
    place.role != PathRole::Output
  })?;
  resolve_config_paths_where(&mut settings, schema.as_value(), &folders.work, |place| {
    place.role == PathRole::Output
  })?;
  let args = config_from_settings(command, &settings)?.args()?;
  let progress = JobProgress::new(emit);
  let outcome = run_command(&args, &folders.work, &NoopCancel, &progress, &progress)?;
  Ok(CommandOutcome {
    output_files: outcome
      .output_files
      .into_iter()
      .map(|file| with_config_alignment_path(file, &folders.inputs))
      .collect(),
  })
}

/// Request to run a command of the web app.
#[derive(Clone, Debug, JsonSchema, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct RunRequest {
  /// Command to run.
  pub command: WebCommand,
  /// Effective configuration of the run, as the config check returned it. Relative input paths name files of the
  /// input folder, relative output paths name files of the working folder.
  pub config: SparseConfig,
  /// Number of threads that the run computes with; the single-threaded module computes with one.
  #[schemars(range(min = 1))]
  pub jobs: usize,
}

impl RunRequest {
  pub fn threads(&self) -> Result<usize, Report> {
    if self.jobs == 0 {
      return make_error!("a run needs at least 1 thread, got 0");
    }
    Ok(self.jobs)
  }
}

pub struct RunFolders {
  pub inputs: PathBuf,
  pub work: PathBuf,
}

impl RunFolders {
  pub fn of_module() -> Self {
    Self {
      inputs: Path::new(RUN_FOLDER).join(INPUT_FOLDER_NAME),
      work: PathBuf::from(RUN_FOLDER),
    }
  }

  pub fn create_work(&self) -> Result<(), Report> {
    fs::create_dir_all(&self.work)
      .wrap_err_with(|| format!("When creating the working folder '{}'", self.work.display()))
  }
}

fn check_input_files(schema: &Schema, settings: &Value, inputs: &Path) -> Result<(), Report> {
  let Value::Object(settings) = settings else {
    return Ok(());
  };
  match input_paths(schema.as_value(), settings)?
    .into_iter()
    .find(|InputPath { place, path }| place.role == PathRole::Input && !inputs.join(path).is_file())
  {
    Some(InputPath { place, path }) => Err(Report::new(MissingInput {
      setting: place.setting,
      path,
    })),
    None => Ok(()),
  }
}

fn with_config_alignment_path(mut file: OutputFile, inputs: &Path) -> OutputFile {
  if let Some(alignment) = &mut file.alignment {
    if let Ok(path) = alignment.path.strip_prefix(inputs) {
      alignment.path = path.to_path_buf();
    }
  }
  file
}
