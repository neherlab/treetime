use crate::config::catalog::{SettingRole, SettingSpec, command_settings};
use crate::web_command::WebCommand;
use app_commands::command::AppCommand;
use app_commands::commands::ancestral::aa_node_data::{cds_selection_names, translation_path};
use app_commands::config::input_paths::{InputPath, input_paths};
use app_commands::json_value::{JsonValue, SparseConfig};
use app_output::output_plan::PathPlaceholder;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::Itertools;
use schemars::JsonSchema;
use serde_json::{Map, Value};
use std::collections::{BTreeMap, BTreeSet};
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
      .flat_map(|spec| match spec.role {
        SettingRole::Output => vec![],
        SettingRole::Input | SettingRole::InputTemplate => {
          let first_files = RunInputs::of(first, &first_inputs, spec);
          let second_files = RunInputs::of(second, &second_inputs, spec);
          let item_settings = (without_paths(&first.config, &first_inputs, &spec.key)
            != without_paths(&second.config, &second_inputs, &spec.key))
          .then(|| setting_difference(spec, first, second))
          .flatten();
          input_difference(spec, &first_files, &second_files)
            .into_iter()
            .chain(item_settings)
            .collect()
        },
        SettingRole::Setting => setting_difference(spec, first, second).into_iter().collect(),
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
  /// Id of each input file of the run, by the path that the configuration names the file with. The page gives each
  /// attached file an id, and a run that reuses the file keeps its id, so two files with the same id are one
  /// attachment; a file attached again gets a new id, also when its bytes are the same.
  pub inputs: BTreeMap<String, String>,
  /// Key of the run among its duplicates: runs with the same command, effective configuration, and input file ids
  /// have the same key.
  pub duplicate_key: String,
  /// Folder that holds the output files of the run, at their paths relative to the working folder of the run; absent
  /// for a run that did not finish.
  pub folder: Option<PathBuf>,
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
  /// Input files, which differ in their paths, their attachments, or both.
  Input {
    /// Key path of the setting that names the files.
    key: String,
    /// Paths of the files the first run read.
    first: Vec<PathBuf>,
    /// Paths of the files the second run read.
    second: Vec<PathBuf>,
    /// Whether both runs read the same attached files; a file attached again counts as another file, also when its
    /// bytes are the same.
    same_content: bool,
  },
}

fn setting_difference(spec: &SettingSpec, first: &ComparedRun, second: &ComparedRun) -> Option<SettingDifference> {
  let first_value = setting_value(&first.config, spec);
  let second_value = setting_value(&second.config, spec);
  (first_value != second_value).then(|| SettingDifference::Setting {
    key: spec.key.clone(),
    first: first_value,
    second: second_value,
  })
}

fn setting_value(settings: &Map<String, Value>, spec: &SettingSpec) -> Option<JsonValue> {
  settings.get(&spec.key).cloned().map(JsonValue)
}

fn without_paths(settings: &Map<String, Value>, inputs: &[InputPath], key: &str) -> Option<Value> {
  let mut value = Value::Object(Map::from_iter([(key.to_owned(), settings.get(key)?.clone())]));
  for input in inputs.iter().filter(|input| input.place.setting == key) {
    if let Some(path) = value.pointer_mut(&input.place.pointer) {
      *path = Value::Null;
    }
  }
  Some(value)
}

fn input_difference(spec: &SettingSpec, first: &RunInputs, second: &RunInputs) -> Option<SettingDifference> {
  let same_content = first.ids() == second.ids();
  (first.paths != second.paths || !same_content).then(|| SettingDifference::Input {
    key: spec.key.clone(),
    first: first.paths.iter().map(PathBuf::from).collect(),
    second: second.paths.iter().map(PathBuf::from).collect(),
    same_content,
  })
}

struct RunInputs<'a> {
  paths: Vec<String>,
  ids: &'a BTreeMap<String, String>,
}

impl<'a> RunInputs<'a> {
  fn of(run: &'a ComparedRun, inputs: &[InputPath], spec: &SettingSpec) -> Self {
    let named = inputs
      .iter()
      .filter(|input| input.place.setting == spec.key)
      .map(|input| input.path.as_str());
    let paths = match spec.role {
      SettingRole::InputTemplate => named
        .flat_map(|template| template_files(run, inputs, template))
        .sorted()
        .dedup()
        .collect(),
      SettingRole::Input | SettingRole::Output | SettingRole::Setting => named.map(str::to_owned).collect(),
    };
    Self {
      paths,
      ids: &run.inputs,
    }
  }

  fn ids(&self) -> Vec<Option<&'a str>> {
    self
      .paths
      .iter()
      .map(|path| self.ids.get(path).map(String::as_str))
      .sorted()
      .collect()
  }
}

fn template_files(run: &ComparedRun, inputs: &[InputPath], template: &str) -> Vec<String> {
  let listed = cds_selection_names(&run.config);
  if !listed.is_empty() {
    return listed
      .iter()
      .map(|cds| translation_path(template, cds).to_string_lossy().into_owned())
      .collect();
  }
  let named: BTreeSet<&str> = inputs.iter().map(|input| input.path.as_str()).collect();
  run
    .inputs
    .keys()
    .filter(|path| !named.contains(path.as_str()) && PathPlaceholder::Cds.value_in(template, path).is_some())
    .cloned()
    .collect()
}
