#[cfg(test)]
mod tests {
  use crate::command::AppCommand;
  use crate::config::input_paths::{InputPath, PathPlace, input_paths};
  use crate::config::properties::PathRole;
  use helpers::mapping;
  use pretty_assertions::assert_eq;
  use serde_json::json;

  #[test]
  fn test_input_paths_lists_top_level_and_nested_alignment_paths() {
    let settings = json!({
      "tree": "tree.nwk",
      "alignment": ["one.fasta", { "path": "two.fasta", "name": "sc2", "annotation": "two.gff3", "partitions": "cds" }],
      "translations": "aa/{cds}.fasta",
      "output_all": "out",
      "cds_selection": ["S"],
    });
    let path = |setting: &str, pointer: &str, role: PathRole, path: &str| InputPath {
      place: PathPlace {
        setting: setting.to_owned(),
        pointer: pointer.to_owned(),
        role,
      },
      path: path.to_owned(),
    };
    let expected = vec![
      path("alignment", "/alignment/0", PathRole::Input, "one.fasta"),
      path("alignment", "/alignment/1/path", PathRole::Input, "two.fasta"),
      path("alignment", "/alignment/1/annotation", PathRole::Input, "two.gff3"),
      path("tree", "/tree", PathRole::Input, "tree.nwk"),
      path(
        "translations",
        "/translations",
        PathRole::InputTemplate,
        "aa/{cds}.fasta",
      ),
      path("output_all", "/output_all", PathRole::Output, "out"),
    ];

    let actual = input_paths(AppCommand::Ancestral.config_schema().as_value(), &mapping(settings));

    assert_eq!(expected, actual.unwrap());
  }

  mod helpers {
    use serde_json::{Map, Value};

    pub(super) fn mapping(value: Value) -> Map<String, Value> {
      match value {
        Value::Object(settings) => settings,
        other => panic!("expected a mapping of settings, got {other}"),
      }
    }
  }
}
