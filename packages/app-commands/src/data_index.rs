use crate::command::AppCommand;
use crate::input_kind::InputKind;
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;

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
  /// Text of the file, with each input path replaced by the logical name of its file; comments, quoting, and the
  /// other settings stay as the file has them.
  pub content: String,
  /// The input files of the configuration, each once, in the order the text names them first.
  pub files: Vec<IndexedConfigFile>,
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

/// One input file of an example configuration.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IndexedConfigFile {
  /// Path of the file relative to the data folder.
  pub path: String,
  /// Logical name of the file: the path that `content` names it with, relative to the deepest folder that holds the
  /// configuration and every input file of it, with `/` separators. The web app mounts the file under this name.
  pub name: String,
}
