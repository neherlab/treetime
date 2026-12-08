use crate::check_inputs::InputKind;
use app_commands::command::AppCommand;
use app_commands::config::input_paths::{InputPath, input_paths};
use app_commands::config::properties::{PathRole, setting_properties};
use app_commands::config::resolve_paths::resolve_config_paths_where;
use app_commands::yaml::yaml_value_read_str;
use app_datasets::{DatasetFiles, ExampleFile, TREE_FILE, example_configs, group_datasets};
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use relative_path::{Component, RelativePath};
use schemars::JsonSchema;
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::str::FromStr;
use strum::VariantNames;
use treetime_utils::io::compression::remove_compression_ext;
use treetime_utils::{make_error, make_report};

pub const DATA_INDEX_FILE: &str = "index.json";

const PIPELINE_COMMAND: &str = "pipeline";

const DATASET_INPUTS: [(InputKind, &[&str]); 3] = [
  (InputKind::Tree, &[TREE_FILE]),
  (InputKind::Alignment, &["aln.fasta"]),
  (InputKind::Metadata, &["metadata.tsv", "metadata.csv"]),
];

/// Index of the example data in the `data/` folder of the repository: every tracked file outside hidden files and
/// folders, the datasets, the example configurations of the commands, and the example pipelines. Every path is relative to `data/` and uses `/`
/// separators. The apps read the example data only through this index.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct DataIndex {
  /// Every tracked file of the data folder except the index itself and hidden files and folders (a path component
  /// that starts with `.`), sorted by path.
  pub files: Vec<IndexedFile>,
  /// Folders that hold a `tree.nwk`, with the files that fill command inputs, sorted by name.
  pub datasets: Vec<IndexedDataset>,
  /// Example configurations of the commands the application runs, sorted by path.
  pub configs: Vec<IndexedConfig>,
  /// Example pipeline configurations, sorted by path.
  pub pipelines: Vec<IndexedPipeline>,
}

impl DataIndex {
  pub fn new(
    paths: Vec<String>,
    mut size: impl FnMut(&str) -> Result<u64, Report>,
    read: impl FnMut(&str) -> Result<String, Report>,
    pipeline_steps: impl Fn(&str) -> Result<Vec<IndexedStep>, Report>,
  ) -> Result<Self, Report> {
    if let Some(path) = paths.iter().find(|path| !is_data_path(path)) {
      return make_error!("the file list names '{path}', which is not a normalized path relative to the data folder");
    }
    let files: Vec<IndexedFile> = paths
      .into_iter()
      .filter(|path| is_example_file(path))
      .sorted()
      .dedup()
      .map(|path| {
        let size = size(&path)?;
        Ok::<_, Report>(IndexedFile { path, size })
      })
      .try_collect()?;
    let tracked: BTreeSet<&str> = files.iter().map(|file| file.path.as_str()).collect();
    let datasets = group_datasets(tracked.iter().copied())
      .iter()
      .map(IndexedDataset::new)
      .collect();
    let commands = AppCommand::VARIANTS
      .iter()
      .copied()
      .chain([PIPELINE_COMMAND])
      .collect_vec();
    let (pipelines, configs): (Vec<_>, Vec<_>) = example_configs(tracked.iter().copied(), read, &commands)?
      .into_iter()
      .partition(|example| example.command == PIPELINE_COMMAND);
    let configs = configs
      .into_iter()
      .map(|example| IndexedConfig::new(example, &tracked))
      .try_collect()?;
    let pipelines = pipelines
      .into_iter()
      .map(|example| IndexedPipeline::new(example, &pipeline_steps))
      .try_collect()?;
    Ok(Self {
      files,
      datasets,
      configs,
      pipelines,
    })
  }
}

/// A tracked file of the data folder.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedFile {
  /// Path relative to the data folder.
  pub path: String,
  /// Size in bytes.
  pub size: u64,
}

/// A folder of the data folder that holds a `tree.nwk`.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedDataset {
  /// Path of the folder relative to the data folder.
  pub name: String,
  /// The files of the folder that fill command inputs, at most one per kind. A compressed file fills the input of its
  /// uncompressed name.
  pub inputs: Vec<IndexedInput>,
}

impl IndexedDataset {
  fn new(dataset: &DatasetFiles) -> Self {
    Self {
      name: dataset.name.clone(),
      inputs: dataset_inputs(dataset)
        .map(|(kind, file)| IndexedInput {
          kind,
          path: join_data_path(&dataset.name, file),
        })
        .collect(),
    }
  }
}

/// A file of a dataset that fills a command input.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedInput {
  /// Input the file fills.
  pub kind: InputKind,
  /// Path of the file relative to the data folder.
  pub path: String,
}

/// An example configuration of one command.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedConfig {
  /// Path of the file relative to the data folder.
  pub path: String,
  /// Command the configuration is for, taken from the `$schema` URL of its `yaml-language-server` directive. It may be
  /// a command that only the command-line tool runs.
  #[schemars(with = "String")]
  pub command: AppCommand,
  /// Title of the example: the first comment line after the directive.
  pub title: String,
  /// Folder of the file relative to the data folder, which relative paths in the file resolve from.
  pub folder: String,
  /// Text of the file.
  pub content: String,
  /// The files that each input setting of the configuration reads, by setting key, in the order of the configuration.
  pub inputs: BTreeMap<String, Vec<IndexedConfigInput>>,
}

impl IndexedConfig {
  fn new(example: ExampleFile, tracked: &BTreeSet<&str>) -> Result<Self, Report> {
    let path = example.path;
    let command = AppCommand::from_str(&example.command)
      .map_err(|err| make_report!("example `{path}` names an unknown command: {err}"))?;
    let folder = data_folder(&path).to_owned();
    let inputs = config_inputs(command, &example.content, &folder, tracked)
      .wrap_err_with(|| format!("When indexing the input files of example configuration '{path}'"))?;
    Ok(Self {
      path,
      command,
      title: example.title,
      folder,
      content: example.content,
      inputs,
    })
  }
}

/// One input file of an example configuration.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedConfigInput {
  /// Path of the file relative to the data folder.
  pub path: String,
  /// JSON pointer of the file's path in the configuration, for example `/alignment/0/annotation`.
  pub pointer: String,
}

/// An example pipeline configuration.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedPipeline {
  /// Path of the file relative to the data folder.
  pub path: String,
  /// Title of the example: the first comment line after the directive.
  pub title: String,
  /// Steps of the pipeline, in the order they run.
  pub steps: Vec<IndexedStep>,
}

impl IndexedPipeline {
  fn new(
    example: ExampleFile,
    pipeline_steps: &impl Fn(&str) -> Result<Vec<IndexedStep>, Report>,
  ) -> Result<Self, Report> {
    let steps = pipeline_steps(&example.content)
      .wrap_err_with(|| format!("When reading the steps of example pipeline '{}'", example.path))?;
    Ok(Self {
      path: example.path,
      title: example.title,
      steps,
    })
  }
}

/// One step of an example pipeline.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedStep {
  /// Name of the step.
  pub name: String,
  /// Command the step runs. It may be a command that only the command-line tool runs.
  #[schemars(with = "String")]
  pub command: AppCommand,
}

fn dataset_inputs(dataset: &DatasetFiles) -> impl Iterator<Item = (InputKind, &String)> {
  DATASET_INPUTS.iter().filter_map(move |(kind, names)| {
    names
      .iter()
      .find_map(|name| {
        dataset
          .files
          .iter()
          .find(|file| remove_compression_ext(file.as_str()) == Path::new(name))
      })
      .map(|file| (*kind, file))
  })
}

fn is_data_path(path: &str) -> bool {
  let normalized = RelativePath::new(path).normalize();
  !path.is_empty()
    && normalized.as_str() == path
    && !matches!(normalized.components().next(), Some(Component::ParentDir))
}

fn is_example_file(path: &str) -> bool {
  path != DATA_INDEX_FILE && !path.split('/').any(|component| component.starts_with('.'))
}

fn join_data_path(folder: &str, file: &str) -> String {
  if folder.is_empty() {
    file.to_owned()
  } else {
    format!("{folder}/{file}")
  }
}

fn data_folder(path: &str) -> &str {
  path.rsplit_once('/').map_or("", |(folder, _)| folder)
}

fn config_inputs(
  command: AppCommand,
  content: &str,
  folder: &str,
  tracked: &BTreeSet<&str>,
) -> Result<BTreeMap<String, Vec<IndexedConfigInput>>, Report> {
  let schema = command.config_schema();
  let properties = setting_properties(schema.as_value())?;
  let mut document = yaml_value_read_str(content)?;
  if let Some(template) = properties
    .iter()
    .find(|property| property.path_role == Some(PathRole::InputTemplate) && document.get(&property.key).is_some())
  {
    return make_error!(
      "the input template setting `{}` names files by a placeholder, which the index cannot list",
      template.key
    );
  }
  let input_keys: BTreeSet<&str> = properties
    .iter()
    .filter(|property| property.path_role == Some(PathRole::Input))
    .map(|property| property.key.as_str())
    .collect();
  resolve_config_paths_where(&mut document, schema.as_value(), Path::new(folder), |place| {
    input_keys.contains(place.setting.as_str())
  })?;
  let Value::Object(settings) = &document else {
    return make_error!("a command configuration must be a mapping of settings");
  };
  let mut files = BTreeMap::<String, Vec<IndexedConfigInput>>::new();
  for InputPath { place, path } in input_paths(schema.as_value(), settings)? {
    if place.role != PathRole::Input {
      continue;
    }
    let file =
      tracked_path(&path, tracked).wrap_err_with(|| format!("When reading the input setting `{}`", place.setting))?;
    files.entry(place.setting).or_default().push(IndexedConfigInput {
      path: file,
      pointer: place.pointer,
    });
  }
  Ok(files)
}

fn tracked_path(path: &str, tracked: &BTreeSet<&str>) -> Result<String, Report> {
  if Path::new(path).has_root() {
    return make_error!("the path '{path}' is outside the data folder");
  }
  let normalized = RelativePath::new(path).normalize();
  if matches!(normalized.components().next(), Some(Component::ParentDir)) {
    return make_error!("the path '{path}' leaves the data folder");
  }
  if !tracked.contains(normalized.as_str()) {
    return make_error!("the path '{path}' names no tracked file of the data folder");
  }
  Ok(normalized.into_string())
}
