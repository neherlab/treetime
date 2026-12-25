#[cfg(test)]
mod tests {
  use crate::check_inputs::{AlignmentFacts, AnnotationFacts, InputFacts};
  use crate::command::AppCommandExt;
  use crate::partition_preview::partition_preview;
  use crate::run_checks::{CheckFix, SettingPatch};
  use app_commands::command::AppCommand;
  use app_commands::json_value::JsonValue;
  use helpers::{facts, item};
  use pretty_assertions::assert_eq;
  use serde_json::json;

  #[test]
  fn test_partition_preview_fix_replaces_the_label_on_the_failing_axis_only() {
    let rules = json!([{ "cds": ["b"], "peptides": ["b"] }, { "cds": "rest" }]);
    let fixed = json!([{ "cds": ["B"], "peptides": ["b"] }, { "cds": "rest" }]);
    let config = AppCommand::Ancestral
      .config_over_defaults(&json!({ "alignment": [item(&rules)] }))
      .unwrap();
    let expected = CheckFix {
      label: "Use 'B'".to_owned(),
      patch: vec![SettingPatch {
        key: "alignment".to_owned(),
        value: Some(JsonValue(json!([item(&fixed)]))),
      }],
    };
    let preview = partition_preview(&config, Some(&facts())).unwrap();
    assert_eq!(Some(expected), preview.error.and_then(|error| error.fix));
  }

  mod helpers {
    use super::{AlignmentFacts, AnnotationFacts, InputFacts};
    use indoc::indoc;
    use serde_json::{Value, json};
    use std::path::PathBuf;
    use treetime_io::annotation::read::annotation_parse;

    pub(super) fn item(rules: &Value) -> Value {
      json!({ "path": "aln.fasta", "annotation": "annotation.gff3", "partitions": rules })
    }

    pub(super) fn facts() -> InputFacts {
      let annotation = annotation_parse(indoc! {"
        ##gff-version 3
        ##sequence-region seq 1 30
        seq\t.\tCDS\t1\t9\t.\t+\t0\tName=A
        seq\t.\tCDS\t10\t18\t.\t+\t0\tName=B
        seq\t.\tCDS\t19\t24\t.\t+\t0\tName=C
        seq\t.\tCDS\t25\t30\t.\t+\t0\tName=D
      "})
      .unwrap();
      InputFacts {
        alignments: vec![AlignmentFacts {
          number: 1,
          path: PathBuf::from("aln.fasta"),
          sequences: 2,
          min_length: 30,
          max_length: 30,
          duplicate_names: vec![],
          tips_without_sequence: None,
          variable_sites: None,
        }],
        annotations: vec![AnnotationFacts {
          alignment: 1,
          path: PathBuf::from("annotation.gff3"),
          cds: vec![],
          rejected: vec![],
          notes: vec![],
          annotation,
        }],
        ..InputFacts::default()
      }
    }
  }
}
