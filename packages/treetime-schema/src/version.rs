use deser::Serialize;
use schemars::JsonSchema;

pub const TREETIME_VERSION: &str = env!("CARGO_PKG_VERSION");

/// Version of TreeTime and the tree-building methods that this build provides.
#[derive(Clone, Debug, JsonSchema, Serialize)]
pub struct VersionInfo {
  /// Version of TreeTime.
  pub version: &'static str,
  /// Values of `tree_builder` that this build of TreeTime can run, as the configuration spells them.
  pub tree_builders: Vec<String>,
}
