#[cfg(test)]
mod tests {
  use crate::config::properties::setting_properties;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use treetime_utils::assert_error;

  #[rustfmt::skip]
  #[rstest]
  #[case::tree_builder_params(json!({ "$ref": "#/$defs/TreeBuilderParams", "x-unset": true }), Ok(vec!["params"]))]
  #[case::other_definition(   json!({ "$ref": "#/$defs/OtherParams" }),                       Err("config key `params` holds a group of settings: every setting of a command must be a top-level key of its config"))]
  #[case::inline_object(      json!({ "type": "object", "properties": { "a": { "type": "integer" } } }), Err("config key `params` holds a group of settings: every setting of a command must be a top-level key of its config"))]
  #[trace]
  fn test_properties_accept_only_the_tree_builder_params_as_an_object_setting(
    #[case] property: Value,
    #[case] expected: Result<Vec<&str>, &str>,
  ) {
    let group = json!({ "type": "object", "properties": { "a": { "type": "integer" } } });
    let schema = json!({
      "properties": { "params": property },
      "$defs": { "TreeBuilderParams": group, "OtherParams": group },
    });

    let actual = setting_properties(&schema)
      .map(|properties| properties.into_iter().map(|property| property.key).collect_vec());
    match expected {
      Ok(keys) => assert_eq!(keys, actual.unwrap()),
      Err(message) => assert_error!(actual, message),
    }
  }
}
