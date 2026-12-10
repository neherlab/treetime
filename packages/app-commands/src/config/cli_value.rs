use crate::config::load::read_settings;
use crate::config::schema::draft2020_generator;
use crate::config::schema_check::schema_diagnostics_prefixed;
use crate::config::source::{RawDiagnostic, escape_pointer};
use crate::yaml::yaml_value_read_str;
use deser::de::DeserializeOwned;
use itertools::Itertools;
use schemars::JsonSchema;
use treetime_utils::error::report_to_string;

pub fn parse_setting_value<T: JsonSchema + DeserializeOwned>(key: &str, text: &str) -> Result<T, String> {
  let value = yaml_value_read_str(text).map_err(|report| report_to_string(&report))?;
  let schema = draft2020_generator().into_root_schema_for::<T>();
  let problems = schema_diagnostics_prefixed(&value, &schema, false, &format!("/{}", escape_pointer(key)))
    .iter()
    .map(RawDiagnostic::located_message)
    .join("; ");
  if !problems.is_empty() {
    return Err(problems);
  }
  read_settings(&value).map_err(|report| report_to_string(&report))
}
