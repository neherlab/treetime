#[cfg(test)]
mod tests {
  use crate::check_inputs::{AlignmentFacts, AnnotationFacts, InputFacts};
  use crate::command::AppCommandExt;
  use crate::partition_preview::partition_preview;
  use crate::run_checks::{CheckFix, SettingPatch};
  use app_commands::command::AppCommand;
  use app_commands::json_value::JsonValue;
  use helpers::{facts, item};
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use std::path::PathBuf;
  use treetime_io::annotation::read::annotation_parse;

  #[rustfmt::skip]
  #[rstest]
  #[case::add_cds_rest(
    json!([{ "cds": ["A"] }]),
    "Add a rule for the other CDSs (`cds: rest`)",
    json!([{ "cds": ["A"] }, { "cds": "rest" }])
  )]
  #[case::name_rule(
    json!([{ "cds": ["A", "B", "C", "D"] }]),
    "Name rule 1 'rule1'",
    json!([{ "name": "rule1", "cds": ["A", "B", "C", "D"] }])
  )]
  #[case::replace_label(
    json!([{ "cds": ["b"] }, { "cds": "rest" }]),
    "Use 'B'",
    json!([{ "cds": ["B"] }, { "cds": "rest" }])
  )]
  #[case::replace_label_on_failing_axis_only(
    json!([{ "cds": ["b"], "peptides": ["b"] }, { "cds": "rest" }]),
    "Use 'B'",
    json!([{ "cds": ["B"], "peptides": ["b"] }, { "cds": "rest" }])
  )]
  #[case::replace_label_listed_in_block(
    json!([{ "cds": ["B", "b"] }, { "cds": "rest" }]),
    "Use 'B'",
    json!([{ "cds": ["B"] }, { "cds": "rest" }])
  )]
  #[case::replace_label_listed_in_other_block(
    json!([{ "cds": [["B"], ["b"]] }, { "cds": "rest" }]),
    "Use 'B'",
    json!([{ "cds": [["B"]] }, { "cds": "rest" }])
  )]
  #[trace]
  fn test_partition_preview_fix_patches_the_alignment_setting(
    #[case] rules: Value,
    #[case] label: &str,
    #[case] fixed: Value,
  ) {
    let config = AppCommand::Ancestral
      .config_over_defaults(&json!({ "alignment": [item(&rules)] }))
      .unwrap();
    let expected = CheckFix {
      label: label.to_owned(),
      patch: vec![SettingPatch {
        key: "alignment".to_owned(),
        value: Some(JsonValue(json!([item(&fixed)]))),
      }],
    };
    let preview = partition_preview(&config, Some(&facts())).unwrap();
    assert_eq!(Some(expected), preview.error.and_then(|error| error.fix));
  }

  mod helpers {
    use super::*;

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
