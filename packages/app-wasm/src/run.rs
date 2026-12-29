use crate::command::{CommandOutcome, config_from_settings, run_command};
use crate::error::MissingInput;
use crate::events::{JobEvent, JobProgress};
use crate::web_command::WebCommand;
use crate::working_folder::in_working_folder;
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
use treetime_utils::io::fs::is_file;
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
  in_working_folder(&folders.inputs, || {
    resolve_config_paths_where(&mut settings, schema.as_value(), &folders.work, |place| {
      place.role == PathRole::Output
    })?;
    let args = config_from_settings(command, &settings)?.args()?;
    let progress = JobProgress::new(emit);
    run_command(&args, &folders.work, &progress, &progress)
  })?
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
    .filter(|InputPath { place, .. }| place.role == PathRole::Input)
    .map(|input| is_file(inputs.join(&input.path)).map(|exists| (!exists).then_some(input)))
    .find_map(Result::transpose)
    .transpose()?
  {
    Some(InputPath { place, path }) => Err(Report::new(MissingInput {
      setting: place.setting,
      path,
    })),
    None => Ok(()),
  }
}
