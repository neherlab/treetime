use treetime::build::method::available_methods;
use treetime_schema::{TREETIME_VERSION, VersionInfo};

pub fn version_info() -> VersionInfo {
  VersionInfo {
    version: TREETIME_VERSION,
    tree_builders: available_methods().iter().map(ToString::to_string).collect(),
  }
}
