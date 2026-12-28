use crate::cli::diagnostics::entry::check_pipeline;
use crate::cli::pipeline::resolve::PipelineDoc;
use app_commands::command::AppCommand;
use app_commands::config::directive::text_schema_command;
use app_commands::config::input_paths::{InputPath, input_paths};
use app_commands::config::properties::{PathRole, setting_properties};
use app_commands::config::resolve_paths::resolve_config_paths_where;
use app_commands::config::source::{ConfigSource, parse_config_document};
use app_commands::data_index::{
  DataIndex, IndexedConfig, IndexedConfigFile, IndexedDataset, IndexedFile, IndexedInput, IndexedPipeline, IndexedStep,
};
use app_commands::input_kind::InputKind;
use app_commands::yaml::yaml_value_read_str;
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use relative_path::{Component, RelativePath};
use serde_json::Value;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::iter;
use std::ops::Range;
use std::path::Path;
use std::str::FromStr;
use strum::VariantNames;
use treetime_utils::io::compression::remove_compression_ext;
use treetime_utils::io::fs::read_file_to_string;
use treetime_utils::io::json::{JsonPretty, json_write_str};
use treetime_utils::{make_error, make_report};

const DATA_INDEX_FILE: &str = "index.json";

const CONFIG_SOURCE: &str = "config.yaml";

const QUOTES: [char; 2] = ['"', '\''];

const PIPELINE_COMMAND: &str = "pipeline";

const PIPELINE_SOURCE: &str = "pipeline.yaml";

const TREE_FILE: &str = "tree.nwk";

const YAML_EXTENSIONS: [&str; 2] = ["yaml", "yml"];

const DATASET_INPUTS: [(InputKind, &[&str]); 3] = [
  (InputKind::Tree, &[TREE_FILE]),
  (InputKind::Alignment, &["aln.fasta"]),
  (InputKind::Metadata, &["metadata.tsv", "metadata.csv"]),
];

pub fn generate_data_index(data_dir: &Path, file_list: &str) -> Result<DataIndex, Report> {
  let paths = file_list
    .split('\0')
    .filter(|path| !path.is_empty())
    .map(str::to_owned)
    .collect_vec();
  build_data_index(
    paths,
    |path| file_size(&data_dir.join(path)),
    |path| read_file_to_string(data_dir.join(path)),
    pipeline_steps,
  )
}

pub fn build_data_index(
  paths: Vec<String>,
  mut size: impl FnMut(&str) -> Result<u64, Report>,
  read: impl FnMut(&str) -> Result<String, Report>,
  pipeline_steps: impl Fn(&str) -> Result<Vec<IndexedStep>, Report>,
) -> Result<DataIndex, Report> {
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
    .map(indexed_dataset)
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
    .map(|example| indexed_config(example, &tracked))
    .try_collect()?;
  let pipelines = pipelines
    .into_iter()
    .map(|example| indexed_pipeline(example, &pipeline_steps))
    .try_collect()?;
  Ok(DataIndex {
    files,
    datasets,
    configs,
    pipelines,
  })
}

pub fn pipeline_steps(text: &str) -> Result<Vec<IndexedStep>, Report> {
  let source = ConfigSource::new(PIPELINE_SOURCE, text);
  let value = parse_config_document(&source, text)?;
  check_pipeline(&source, &value)?;
  PipelineDoc::from_value(value)?
    .steps
    .into_iter()
    .map(|step| {
      let command = AppCommand::from_str(&step.tag)
        .map_err(|err| make_report!("pipeline step `{}` runs an unknown command: {err}", step.name))?;
      Ok(IndexedStep {
        name: step.name,
        command,
      })
    })
    .try_collect()
}

pub(crate) fn group_datasets<'a>(paths: impl IntoIterator<Item = &'a str>) -> Vec<DatasetFiles> {
  paths
    .into_iter()
    .filter_map(split_path)
    .filter(|(_, name)| !name.starts_with('.'))
    .into_group_map()
    .into_iter()
    .filter(|(_, files)| files.contains(&TREE_FILE))
    .map(|(folder, files)| DatasetFiles {
      name: folder.to_owned(),
      files: files.into_iter().map(str::to_owned).sorted().collect(),
    })
    .sorted_by(|a, b| a.name.cmp(&b.name))
    .collect()
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DatasetFiles {
  pub name: String,
  pub files: Vec<String>,
}

pub(crate) fn example_configs<'a>(
  paths: impl IntoIterator<Item = &'a str>,
  mut read: impl FnMut(&str) -> Result<String, Report>,
  commands: &[&str],
) -> Result<Vec<ExampleFile>, Report> {
  let mut examples = Vec::new();
  for path in paths.into_iter().sorted() {
    if !is_yaml(path) || split_path(path).is_none_or(|(_, name)| name.starts_with('.')) {
      continue;
    }
    if let Some(example) = parse_example_config(path, &read(path)?, commands) {
      examples.push(example);
    }
  }
  Ok(examples)
}

pub(crate) fn parse_example_config(path: &str, content: &str, commands: &[&str]) -> Option<ExampleFile> {
  let command = text_schema_command(content)?;
  if !commands.contains(&command) {
    return None;
  }
  let title = content
    .lines()
    .map(str::trim)
    .skip_while(|line| line.is_empty())
    .skip(1)
    .filter_map(|line| line.strip_prefix('#'))
    .map(str::trim)
    .find(|text| !text.is_empty())?;
  Some(ExampleFile {
    path: path.to_owned(),
    command: command.to_owned(),
    title: title.to_owned(),
    content: content.to_owned(),
  })
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ExampleFile {
  pub path: String,
  pub command: String,
  pub title: String,
  pub content: String,
}

fn indexed_dataset(dataset: &DatasetFiles) -> IndexedDataset {
  IndexedDataset {
    name: dataset.name.clone(),
    inputs: dataset_inputs(dataset)
      .map(|(kind, file)| IndexedInput {
        kind,
        path: join_data_path(&dataset.name, file),
      })
      .collect(),
  }
}

fn indexed_config(example: ExampleFile, tracked: &BTreeSet<&str>) -> Result<IndexedConfig, Report> {
  let path = example.path;
  let command = AppCommand::from_str(&example.command)
    .map_err(|err| make_report!("example `{path}` names an unknown command: {err}"))?;
  let folder = data_folder(&path);
  let inputs = config_inputs(command, &example.content, folder, tracked)
    .wrap_err_with(|| format!("When indexing the input files of example configuration '{path}'"))?;
  let depth = shared_depth(iter::once(folder).chain(inputs.iter().map(|input| data_folder(&input.path))));
  let named = inputs
    .into_iter()
    .map(|input| NamedInput {
      name: input.path.split('/').skip(depth).join("/"),
      input,
    })
    .collect_vec();
  let content = with_logical_names(command, &path, &example.content, &named)
    .wrap_err_with(|| format!("When naming the input files of example configuration '{path}'"))?;
  let files = named
    .into_iter()
    .sorted_by_key(|named| named.input.offset)
    .unique_by(|named| named.input.path.clone())
    .map(|named| IndexedConfigFile {
      path: named.input.path,
      name: named.name,
    })
    .collect();
  Ok(IndexedConfig {
    path,
    command,
    title: example.title,
    content,
    files,
  })
}

fn indexed_pipeline(
  example: ExampleFile,
  pipeline_steps: &impl Fn(&str) -> Result<Vec<IndexedStep>, Report>,
) -> Result<IndexedPipeline, Report> {
  let steps = pipeline_steps(&example.content)
    .wrap_err_with(|| format!("When reading the steps of example pipeline '{}'", example.path))?;
  Ok(IndexedPipeline {
    path: example.path,
    title: example.title,
    steps,
  })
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
) -> Result<Vec<ConfigInput>, Report> {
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
  let source = ConfigSource::new(CONFIG_SOURCE, content);
  input_paths(schema.as_value(), settings)?
    .into_iter()
    .filter(|InputPath { place, .. }| place.role == PathRole::Input)
    .map(|InputPath { place, path }| {
      let path =
        tracked_path(&path, tracked).wrap_err_with(|| format!("When reading the input setting `{}`", place.setting))?;
      let span = source
        .value_span(&place.pointer)
        .ok_or_else(|| make_report!("the text has no value at `{}`", place.pointer))?;
      Ok(ConfigInput {
        path,
        pointer: place.pointer,
        offset: span.offset,
        length: span.length,
      })
    })
    .try_collect()
}

struct ConfigInput {
  path: String,
  pointer: String,
  offset: usize,
  length: usize,
}

struct NamedInput {
  input: ConfigInput,
  name: String,
}

fn shared_depth<'a>(folders: impl Iterator<Item = &'a str>) -> usize {
  folders
    .map(|folder| folder.split('/').filter(|part| !part.is_empty()).collect_vec())
    .reduce(|shared, parts| {
      izip!(shared, parts)
        .take_while(|(a, b)| a == b)
        .map(|(a, _)| a)
        .collect()
    })
    .map_or(0, |shared| shared.len())
}

fn with_logical_names(command: AppCommand, path: &str, content: &str, named: &[NamedInput]) -> Result<String, Report> {
  let written = config_inputs_unresolved(command, content)?;
  let mut text = content.to_owned();
  for NamedInput { input, name } in named.iter().sorted_by_key(|named| Reverse(named.input.offset)) {
    if written.get(&input.pointer) == Some(name) {
      continue;
    }
    let range = scalar_range(content, input.offset, input.length)
      .ok_or_else(|| make_report!("the text has no scalar at `{}`", input.pointer))?;
    let quote = content
      .get(range.clone())
      .and_then(|raw| raw.chars().next())
      .filter(|first| QUOTES.contains(first));
    text.replace_range(range, &scalar(name, quote)?);
  }
  let named_paths = config_inputs_unresolved(command, &text)?;
  for NamedInput { input, name } in named {
    if named_paths.get(&input.pointer) != Some(name) {
      return make_error!(
        "the text of '{path}' names `{}` at `{}` after the replacement, instead of `{name}`",
        named_paths.get(&input.pointer).map_or("nothing", String::as_str),
        input.pointer
      );
    }
  }
  Ok(text)
}

fn scalar_range(content: &str, offset: usize, length: usize) -> Option<Range<usize>> {
  let raw = content.get(offset..offset + length)?;
  if QUOTES
    .iter()
    .any(|quote| raw.len() >= 2 && raw.starts_with(*quote) && raw.ends_with(*quote))
  {
    return Some(offset..offset + length);
  }
  let before = content.get(..offset)?.chars().next_back();
  let after = content.get(offset + length..)?.chars().next();
  Some(match (before, after) {
    (Some(open), Some(close)) if open == close && QUOTES.contains(&open) => {
      offset - open.len_utf8()..offset + length + close.len_utf8()
    },
    _ => offset..offset + length,
  })
}

fn scalar(name: &str, quote: Option<char>) -> Result<String, Report> {
  match quote {
    Some('\'') => Ok(format!("'{}'", name.replace('\'', "''"))),
    Some(_) => json_write_str(&name, JsonPretty(false)),
    None if yaml_value_read_str(name)? == Value::String(name.to_owned()) => Ok(name.to_owned()),
    None => json_write_str(&name, JsonPretty(false)),
  }
}

fn config_inputs_unresolved(command: AppCommand, text: &str) -> Result<BTreeMap<String, String>, Report> {
  let schema = command.config_schema();
  let Value::Object(settings) = yaml_value_read_str(text)? else {
    return make_error!("a command configuration must be a mapping of settings");
  };
  Ok(
    input_paths(schema.as_value(), &settings)?
      .into_iter()
      .map(|InputPath { place, path }| (place.pointer, path))
      .collect(),
  )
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

fn is_yaml(path: &str) -> bool {
  Path::new(path)
    .extension()
    .and_then(|extension| extension.to_str())
    .is_some_and(|extension| YAML_EXTENSIONS.contains(&extension))
}

fn split_path(path: &str) -> Option<(&str, &str)> {
  match path.rsplit_once('/') {
    Some((folder, name)) => Some((folder, name)),
    None if path.is_empty() => None,
    None => Some(("", path)),
  }
}

fn file_size(file: &Path) -> Result<u64, Report> {
  fs::metadata(file)
    .map(|metadata| metadata.len())
    .wrap_err_with(|| format!("When reading the size of '{}'", file.display()))
}
