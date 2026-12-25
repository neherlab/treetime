use crate::commands::shared::tree_builder::TreeBuilderParams;
use crate::config::input_paths::nested_path_role;
use crate::config::schema::SCHEMA_KEY;
use crate::config::source::escape_pointer;
use eyre::Report;
use schemars::JsonSchema;
use serde_json::Value;
use std::iter;
use strum_macros::EnumString;
use treetime_utils::{make_error, make_report};

pub const PATH_ROLE_KEY: &str = "x-path";

pub const CLI_FLAG_KEY: &str = "x-cli-flag";

pub const DEFS_PREFIX: &str = "#/$defs/";

pub fn setting_properties(schema: &Value) -> Result<Vec<SettingProperty>, Report> {
  let Some(properties) = schema.get("properties").and_then(Value::as_object) else {
    return Ok(vec![]);
  };
  properties
    .iter()
    .filter(|(key, _)| *key != SCHEMA_KEY)
    .map(|(key, property)| {
      let schema_pointer = format!("/properties/{}", escape_pointer(key));
      if is_setting_group(schema, property) && object_setting(property).is_none() {
        return make_error!(
          "config key `{key}` holds a group of settings: every setting of a command must be a top-level key of its config"
        );
      }
      let path_role = nested_path_role(schema, property)
        .map_err(|report| make_report!("at `{schema_pointer}`: {report}"))?;
      Ok(SettingProperty {
        key: key.clone(),
        schema_pointer,
        path_role,
      })
    })
    .collect()
}

pub fn object_setting(property: &Value) -> Option<ObjectSetting> {
  let definition = property
    .get("$ref")
    .and_then(Value::as_str)
    .and_then(|reference| reference.strip_prefix(DEFS_PREFIX))?;
  (definition == TreeBuilderParams::schema_name()).then_some(ObjectSetting::TreeBuilderParams)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ObjectSetting {
  TreeBuilderParams,
}

pub struct SettingProperty {
  pub key: String,
  pub schema_pointer: String,
  pub path_role: Option<PathRole>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, EnumString)]
#[strum(serialize_all = "kebab-case")]
pub enum PathRole {
  Input,
  InputTemplate,
  Output,
}

fn is_setting_group(schema: &Value, property: &Value) -> bool {
  iter::once(property)
    .chain(
      ["anyOf", "oneOf", "allOf"]
        .iter()
        .filter_map(|key| property.get(*key))
        .filter_map(Value::as_array)
        .flatten(),
    )
    .any(|candidate| {
      candidate.get("properties").is_some()
        || candidate
          .get("$ref")
          .and_then(Value::as_str)
          .and_then(|reference| reference.strip_prefix(DEFS_PREFIX))
          .and_then(|def| schema.pointer(&def_pointer(def)))
          .is_some_and(|def| def.get("properties").is_some())
    })
}

pub fn deref<'a>(schema: &'a Value, node: &'a Value) -> Result<&'a Value, Report> {
  match node.get("$ref").and_then(Value::as_str) {
    None => Ok(node),
    Some(reference) => {
      let name = reference
        .strip_prefix(DEFS_PREFIX)
        .ok_or_else(|| make_report!("schema reference `{reference}` is not a local definition"))?;
      schema
        .pointer(&def_pointer(name))
        .ok_or_else(|| make_report!("schema has no definition `{name}`"))
    },
  }
}

pub fn def_pointer(name: &str) -> String {
  format!("/$defs/{}", escape_pointer(name))
}
