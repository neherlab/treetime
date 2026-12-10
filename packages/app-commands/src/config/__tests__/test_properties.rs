#[cfg(test)]
mod tests {
  use crate::config::properties::setting_properties;
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};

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
      .map(|properties| properties.into_iter().map(|property| property.key).collect_vec())
      .map_err(|report: Report| report.to_string());

    assert_eq!(
      expected.map(|keys| keys.into_iter().map(str::to_owned).collect_vec()).map_err(str::to_owned),
      actual
    );
  }
}
