use deser::Serialize;
use schemars::JsonSchema;
use treetime::build::method::available_methods;

pub fn version_info() -> VersionInfo {
  VersionInfo {
    version: env!("CARGO_PKG_VERSION"),
    tree_builders: available_methods().iter().map(ToString::to_string).collect(),
  }
}

/// Version of TreeTime and the tree-building methods that this build provides.
#[derive(Clone, Debug, JsonSchema, Serialize)]
pub struct VersionInfo {
  /// Version of TreeTime.
  pub version: &'static str,
  /// Values of `tree_builder` that this build of TreeTime can run, as the configuration spells them.
  pub tree_builders: Vec<String>,
}
