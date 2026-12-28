use crate::config::catalog::{SettingRole, SettingSpec, command_settings};
use crate::web_command::WebCommand;
use app_commands::command::AppCommand;
use app_commands::config::input_paths::{InputPath, input_paths};
use app_commands::json_value::{JsonValue, SparseConfig};
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::Itertools;
use schemars::JsonSchema;
use serde_json::{Map, Value};
use std::collections::BTreeMap;
use std::path::PathBuf;
use treetime_schema::skip_serializing_optionals;

pub fn setting_differences(first: &ComparedRun, second: &ComparedRun) -> Result<Vec<SettingDifference>, Report> {
  let schema = AppCommand::from(first.command).config_schema();
  let first_inputs = input_paths(schema.as_value(), &first.config)?;
  let second_inputs = input_paths(schema.as_value(), &second.config)?;
  Ok(
    command_settings(first.command)?
      .settings
      .iter()
      .filter_map(|spec| match spec.role {
        SettingRole::Output => None,
        SettingRole::Input | SettingRole::InputTemplate => input_difference(
          spec,
          &RunInputs::of(first, &first_inputs, &spec.key),
          &RunInputs::of(second, &second_inputs, &spec.key),
        ),
        SettingRole::Setting => {
          let first_value = setting_value(&first.config, spec);
          let second_value = setting_value(&second.config, spec);
          (first_value != second_value).then(|| SettingDifference::Setting {
            key: spec.key.clone(),
            first: first_value,
            second: second_value,
          })
        },
      })
      .collect(),
  )
}

/// A run to compare with another.
#[derive(Clone, Debug, JsonSchema, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct ComparedRun {
  /// Command of the run.
  pub command: WebCommand,
  /// Effective configuration of the run, as the config check returned it.
  pub config: SparseConfig,
  /// Id of the content of each input file of the run, by the path that the configuration names the file with. Two
  /// files with the same id have the same content.
  pub inputs: BTreeMap<String, String>,
  /// Folder that holds the output files of the run, at their paths relative to the working folder of the run; absent
  /// for a run that did not finish.
  pub folder: Option<PathBuf>,
}

impl ComparedRun {
  pub fn same_settings_and_inputs(&self, other: &Self) -> bool {
    self.command == other.command && self.config == other.config && self.inputs == other.inputs
  }
}

/// A setting whose value differs between two runs.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(tag = "kind", rename_all = "kebab-case")]
#[deser(tag = "kind", rename_all = "kebab-case")]
pub enum SettingDifference {
  /// A value that controls the analysis.
  Setting {
    /// Key path of the setting joined with `.`.
    key: String,
    /// Value in the first run; absent when the first run does not set the setting.
    first: Option<JsonValue>,
    /// Value in the second run; absent when the second run does not set the setting.
    second: Option<JsonValue>,
  },
  /// Input files, which differ in their paths, their contents, or both.
  Input {
    /// Key path of the setting that names the files.
    key: String,
    /// Paths of the files the first run read.
    first: Vec<PathBuf>,
    /// Paths of the files the second run read.
    second: Vec<PathBuf>,
    /// Whether the files of both runs have the same contents.
    same_content: bool,
  },
}

fn setting_value(settings: &Map<String, Value>, spec: &SettingSpec) -> Option<JsonValue> {
  settings.get(&spec.key).cloned().map(JsonValue)
}

fn input_difference(spec: &SettingSpec, first: &RunInputs, second: &RunInputs) -> Option<SettingDifference> {
  let same_content = first.contents() == second.contents();
  (first.paths != second.paths || !same_content).then(|| SettingDifference::Input {
    key: spec.key.clone(),
    first: first.paths.iter().map(PathBuf::from).collect(),
    second: second.paths.iter().map(PathBuf::from).collect(),
    same_content,
  })
}

struct RunInputs<'a> {
  paths: Vec<&'a str>,
  ids: &'a BTreeMap<String, String>,
}

impl<'a> RunInputs<'a> {
  fn of(run: &'a ComparedRun, inputs: &'a [InputPath], key: &str) -> Self {
    Self {
      paths: inputs
        .iter()
        .filter(|input| input.place.setting == key)
        .map(|input| input.path.as_str())
        .collect(),
      ids: &run.inputs,
    }
  }

  fn contents(&self) -> Vec<Option<&'a str>> {
    self
      .paths
      .iter()
      .map(|path| self.ids.get(*path).map(String::as_str))
      .sorted()
      .collect()
  }
}
