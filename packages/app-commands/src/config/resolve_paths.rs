use crate::config::input_paths::{PathPlace, visit_input_paths};
use eyre::Report;
use serde_json::Value;
use std::path::Path;
use treetime_utils::make_report;

const STDIO_PATH: &str = "-";

pub fn resolve_config_paths(config: &mut Value, schema: &Value, base: &Path) -> Result<(), Report> {
  resolve_config_paths_where(config, schema, base, |_| true)
}

pub fn resolve_config_paths_where(
  config: &mut Value,
  schema: &Value,
  base: &Path,
  include: impl Fn(&PathPlace) -> bool,
) -> Result<(), Report> {
  let Value::Object(settings) = config else {
    return Ok(());
  };
  visit_input_paths(schema, settings, |place, path| {
    if include(place) {
      resolve_string(path, base)
    } else {
      Ok(())
    }
  })
}

fn resolve_string(path: &mut String, base: &Path) -> Result<(), Report> {
  if path.is_empty() || path == STDIO_PATH || Path::new(path.as_str()).is_absolute() {
    return Ok(());
  }
  let joined = base.join(path.as_str());
  *path = joined
    .to_str()
    .ok_or_else(|| make_report!("the path '{}' is not valid UTF-8", joined.display()))?
    .to_owned();
  Ok(())
}
