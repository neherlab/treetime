use crate::config::input_paths::input_paths;
use eyre::Report;
use serde_json::{Map, Value};

pub fn has_path(schema: &Value, key: &str, value: &Value) -> Result<bool, Report> {
  let settings = Map::from_iter([(key.to_owned(), value.clone())]);
  Ok(
    input_paths(schema, &settings)?
      .iter()
      .any(|input| !input.path.is_empty()),
  )
}
