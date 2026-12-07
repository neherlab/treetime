#[cfg(test)]
mod tests {
  use crate::command::AppCommand;
  use crate::commands::shared::alignment::{AlignmentItem, AlignmentList, alignment_item_paths, parse_alignment_item};
  use crate::commands::shared::model::GtrModelNameCli;
  use crate::commands::shared::partition_rules::{AxisValue, PartitionPreset, PartitionRule, PartitionRules};
  use crate::yaml::yaml_read_str;
  use eyre::Report;
  use helpers::{blocks, item, name, positions, rule_name};
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::path::PathBuf;
  use treetime::alphabet::alphabet::AlphabetName;
  use treetime::partition::rules::CodonPosition;
  use treetime_utils::assert_error;

  #[rustfmt::skip]
  #[rstest]
  #[case::bare_path(     "aln.fasta.xz")]
  #[case::map_with_path( "{path: aln.fasta.xz}")]
  #[case::json_map(      r#"{"path": "aln.fasta.xz"}"#)]
  #[trace]
  fn test_alignment_items_bare_path_equals_map_with_path(#[case] text: &str) -> Result<(), Report> {
    let expected = AlignmentItem::from_path("aln.fasta.xz");

    let from_flag = parse_alignment_item(text).map_err(Report::msg)?;
    let from_config: Vec<AlignmentItem> = yaml_read_str(&format!("[{text}]"))?;

    assert_eq!((expected.clone(), vec![expected]), (from_flag, from_config));
    Ok(())
  }

  #[test]
  fn test_alignment_items_flag_value_with_commas_is_one_item() -> Result<(), Report> {
    let expected = AlignmentItem {
      name: Some(name("sc2")),
      annotation: Some(PathBuf::from("annotation.gff3")),
      partitions: Some(PartitionRules::Rules(vec![
        PartitionRule {
          name: Some(rule_name("ORF1ab")),
          cds: Some(AxisValue::Block(vec!["ORF1a".to_owned(), "ORF1b".to_owned()])),
          codon_positions: Some(blocks(&[&[1, 2], &[3]])),
          ..PartitionRule::default()
        },
        PartitionRule {
          cds: Some(AxisValue::EachRest),
          ..PartitionRule::default()
        },
      ])),
      ..AlignmentItem::from_path("aln.fasta.xz")
    };

    let actual = parse_alignment_item(
      "{path: aln.fasta.xz, name: sc2, annotation: annotation.gff3, partitions: [{name: ORF1ab, cds: [ORF1a, ORF1b], \
       codon_positions: [[1, 2], [3]]}, {cds: each-rest}]}",
    )
    .map_err(Report::msg)?;

    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_alignment_items_examples_of_the_partition_rules_parse() -> Result<(), Report> {
    let expected = vec![
      item(
        "aln.fasta.xz",
        None,
        Some("annotation.gff3"),
        PartitionRules::Preset(PartitionPreset::Cds),
      ),
      item(
        "aln.fasta.xz",
        None,
        Some("annotation.gff3"),
        PartitionRules::Preset(PartitionPreset::CodonPositions),
      ),
      item(
        "aln.fasta.xz",
        None,
        Some("annotation.gff3"),
        PartitionRules::Rules(vec![
          PartitionRule {
            name: Some(rule_name("envelope")),
            cds: Some(AxisValue::Block(vec![
              "OPG161".to_owned(),
              "OPG164".to_owned(),
              "OPG185".to_owned(),
            ])),
            ..PartitionRule::default()
          },
          PartitionRule {
            name: Some(rule_name("other-cds")),
            cds: Some(AxisValue::Rest),
            ..PartitionRule::default()
          },
          PartitionRule {
            noncoding: Some(true),
            model: Some(GtrModelNameCli::JC69),
            ..PartitionRule::default()
          },
        ]),
      ),
      item(
        "aln.fasta.xz",
        None,
        Some("NC_045512.2.gff3"),
        PartitionRules::Rules(vec![
          PartitionRule {
            cds: Some(AxisValue::Block(vec!["YP_009724389.1".to_owned()])),
            peptides: Some(AxisValue::Each),
            ..PartitionRule::default()
          },
          PartitionRule {
            cds: Some(AxisValue::EachRest),
            ..PartitionRule::default()
          },
        ]),
      ),
      item(
        "na.fasta.xz",
        Some("na"),
        Some("na.gff3"),
        PartitionRules::Rules(vec![PartitionRule {
          codon_positions: Some(blocks(&[&[1, 2], &[3]])),
          ..PartitionRule::default()
        }]),
      ),
      AlignmentItem {
        reading_frame: Some(1.try_into()?),
        partitions: Some(PartitionRules::Rules(vec![PartitionRule {
          codon_positions: Some(blocks(&[&[1, 2], &[3]])),
          gamma_categories: Some(4.try_into()?),
          sites: Some(vec!["1-1500\\3".parse()?]),
          model_params: Some(vec!["kappa=4".to_owned()]),
          ..PartitionRule::default()
        }])),
        ..AlignmentItem::from_path("aln.fasta.xz")
      },
    ];

    let actual: Vec<AlignmentItem> = yaml_read_str(indoc! {r"
      - { path: aln.fasta.xz, annotation: annotation.gff3, partitions: cds }
      - { path: aln.fasta.xz, annotation: annotation.gff3, partitions: codon-positions }
      - path: aln.fasta.xz
        annotation: annotation.gff3
        partitions:
          - { name: envelope, cds: [OPG161, OPG164, OPG185] }
          - { name: other-cds, cds: rest }
          - { noncoding: true, model: jc69 }
      - path: aln.fasta.xz
        annotation: NC_045512.2.gff3
        partitions:
          - { cds: [YP_009724389.1], peptides: each }
          - { cds: each-rest }
      - { path: na.fasta.xz, name: na, annotation: na.gff3, partitions: [{ codon_positions: [[1, 2], [3]] }] }
      - path: aln.fasta.xz
        reading_frame: 1
        partitions:
          - { codon_positions: [[1, 2], [3]], gamma_categories: 4, sites: ['1-1500\3'], model_params: [kappa=4] }
    "})?;

    assert_eq!(expected, actual);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::all(           "all",            AxisValue::All)]
  #[case::each(          "each",           AxisValue::Each)]
  #[case::rest(          "rest",           AxisValue::Rest)]
  #[case::each_rest(     "each-rest",      AxisValue::EachRest)]
  #[case::block(         "[1, 2]",         AxisValue::Block(positions(&[1, 2])))]
  #[case::blocks(        "[[1, 2], [3]]",  blocks(&[&[1, 2], &[3]]))]
  #[trace]
  fn test_alignment_items_axis_value_forms_parse(
    #[case] text: &str,
    #[case] expected: AxisValue<CodonPosition>,
  ) -> Result<(), Report> {
    let actual: PartitionRule = yaml_read_str(&format!("{{codon_positions: {text}}}"))?;

    assert_eq!(Some(expected), actual.codon_positions);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::unknown_key(         "[{path: a.fasta, partition: cds}]",                         r#"Unexpected: invalid value: `partition`: unknown field `partition`, expected one of `path`, `name`, `annotation`, `reading_frame`, `partitions` at line 1 column 32 (path: [0])"#)]
  #[case::bad_name(            "[{path: a.fasta, name: 'sc 2'}]",                           r#"Unexpected: invalid value: `name`: the alignment name 'sc 2' is not valid: use 1 to 64 letters, digits, '.', '_' and '-', starting with a letter or a digit, and not only digits, because digits label unnamed alignments at line 1 column 30 (path: [0])"#)]
  #[case::digit_name(          "[{path: a.fasta, name: '12'}]",                             r#"Unexpected: invalid value: `name`: the alignment name '12' is not valid: use 1 to 64 letters, digits, '.', '_' and '-', starting with a letter or a digit, and not only digits, because digits label unnamed alignments at line 1 column 28 (path: [0])"#)]
  #[case::annotation_and_frame("[{path: a.fasta, annotation: a.gff3, reading_frame: 1}]",   r#"Unexpected: invalid value: an alignment item sets `annotation` and `reading_frame`: the annotation gives the reading frame of each CDS, so give one of them at line 1 column 54 (path: [0])"#)]
  #[case::reading_frame_four(  "[{path: a.fasta, reading_frame: 4}]",                       r#"Unexpected: invalid value: `reading_frame`: the reading frame 4 is not 1, 2 or 3 at line 1 column 34 (path: [0])"#)]
  #[case::unknown_preset(      "[{path: a.fasta, partitions: genes}]",                      r#"Unexpected: invalid value: `partitions`: give a preset (cds, codon-positions) or a list of partition rules; 'genes' is not a preset at line 1 column 35 (path: [0])"#)]
  #[case::unknown_rule_key(    "[{path: a.fasta, partitions: [{cds: each, gene: S}]}]",     r#"Unexpected: invalid value: `partitions`: partition rule 1: `gene`: unknown field `gene`, expected one of `name`, `cds`, `peptides`, `codon_positions`, `noncoding`, `sites`, `model`, `model_params`, `gamma_categories` at line 1 column 52 (path: [0])"#)]
  #[case::codon_position_four( "[{path: a.fasta, partitions: [{codon_positions: [4]}]}]",   r#"Unexpected: invalid value: `partitions`: partition rule 1: `codon_positions`: an axis takes all, each, rest, each-rest, a list of codon positions, or a list of lists of codon positions: codon position 4 is not 1, 2 or 3 at line 1 column 54 (path: [0])"#)]
  #[case::empty_block(         "[{path: a.fasta, partitions: [{cds: [[A], []]}]}]",         r#"Unexpected: invalid value: `partitions`: partition rule 1: `cds`: an axis list needs at least one label, and each inner list too at line 1 column 48 (path: [0])"#)]
  #[case::repeated_value(      "[{path: a.fasta, partitions: [{cds: [[A], [A]]}]}]",        r#"Unexpected: invalid value: `partitions`: partition rule 1: `cds`: the label A is listed more than once in one axis at line 1 column 49 (path: [0])"#)]
  #[case::mixed_list(          "[{path: a.fasta, partitions: [{cds: [[A], B]}]}]",          r#"Unexpected: invalid value: `partitions`: partition rule 1: `cds`: an axis takes all, each, rest, each-rest, a list of labels, or a list of lists of labels; a list holds either labels or lists, not both at line 1 column 47 (path: [0])"#)]
  #[case::rule_name_slash(     "[{path: a.fasta, partitions: [{name: a/b, cds: each}]}]",   r#"Unexpected: invalid value: `partitions`: partition rule 1: `name`: the partition rule name 'a/b' is not valid: it contains '/', which separates the alignment label from the partition name at line 1 column 54 (path: [0])"#)]
  #[case::gamma_zero(          "[{path: a.fasta, partitions: [{gamma_categories: 0}]}]",    r#"Unexpected: invalid value: `partitions`: partition rule 1: `gamma_categories`: value must be non-zero at line 1 column 53 (path: [0])"#)]
  #[trace]
  fn test_alignment_items_invalid_item_is_an_error(#[case] text: &str, #[case] expected: &str) {
    assert_error!(yaml_read_str::<Vec<AlignmentItem>>(text), expected);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::names_differ_in_case(
    "[{path: a.fasta, name: HA}, {path: b.fasta, name: ha}]",  AppCommand::Ancestral, false, None,
    r#"--alignment items are named 'HA' and 'ha': alignment names must differ in more than letter case"#,
  )]
  #[case::partitions_not_read(
    "[{path: a.fasta, partitions: cds, annotation: a.gff3}]", AppCommand::Prune,     false, None,
    r#"--alignment item 1 sets `partitions` and `annotation`, which `prune` does not read: give the item as a path, or as a map with `path` and `name`"#,
  )]
  #[case::annotation_without_partitions(
    "[{path: a.fasta, annotation: a.gff3}]",                  AppCommand::Ancestral, false, None,
    r#"--alignment item 1 sets `annotation` without `partitions`, and no `--translations` reads it: add `partitions`, or leave the annotation out"#,
  )]
  #[case::annotation_without_partitions_in_timetree(
    "[{path: a.fasta, annotation: a.gff3}]",                  AppCommand::Timetree,  false, None,
    r#"--alignment item 1 sets `annotation` without `partitions`: add `partitions`, or leave the annotation out"#,
  )]
  #[case::reading_frame_without_partitions(
    "[{path: a.fasta, reading_frame: 2}]",                     AppCommand::Optimize,  false, None,
    r#"--alignment item 1 sets `reading_frame` without `partitions`: the reading frame only gives codon positions to partition rules, so add `partitions` or leave the reading frame out"#,
  )]
  #[case::annotation_with_amino_acids(
    "[{path: a.fasta, annotation: a.gff3}]",                  AppCommand::Ancestral, true,  Some(AlphabetName::Aa),
    r#"--alignment item 1 sets an annotation or a reading frame, which give nucleotide positions, so it needs the alphabet nuc, but the alphabet is aa"#,
  )]
  #[trace]
  fn test_alignment_items_run_checks_reject_items(
    #[case] text: &str,
    #[case] command: AppCommand,
    #[case] translations: bool,
    #[case] alphabet: Option<AlphabetName>,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let items = AlignmentList {
      setting: "alignment",
      items: yaml_read_str(text)?,
    };

    assert_error!(alignment_item_paths(command, &items, translations, alphabet), expected);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::distinct_names(        "[{path: a.fasta, name: HA}, {path: b.fasta, name: NA}]", false)]
  #[case::annotation_translated( "[{path: a.fasta, annotation: a.gff3}]",                  true)]
  #[trace]
  fn test_alignment_items_run_checks_accept_items(#[case] text: &str, #[case] translations: bool) -> Result<(), Report> {
    let items = AlignmentList {
      setting: "alignment",
      items: yaml_read_str(text)?,
    };
    let expected = items.items.iter().map(|item| item.path.clone()).collect::<Vec<_>>();

    let actual = alignment_item_paths(AppCommand::Ancestral, &items, translations, Some(AlphabetName::Nuc))?;

    assert_eq!(expected, actual);
    Ok(())
  }

  mod helpers {
    use crate::commands::shared::alignment::{AlignmentItem, AlignmentName};
    use crate::commands::shared::partition_rules::{AxisValue, PartitionRules};
    use std::path::PathBuf;
    use treetime::partition::rules::{CodonPosition, RuleName};

    pub(super) fn name(text: &str) -> AlignmentName {
      text.to_owned().try_into().unwrap()
    }

    pub(super) fn rule_name(text: &str) -> RuleName {
      text.to_owned().try_into().unwrap()
    }

    pub(super) fn positions(values: &[u8]) -> Vec<CodonPosition> {
      values.iter().map(|value| (*value).try_into().unwrap()).collect()
    }

    pub(super) fn blocks(values: &[&[u8]]) -> AxisValue<CodonPosition> {
      AxisValue::Blocks(values.iter().map(|block| positions(block)).collect())
    }

    pub(super) fn item(
      path: &str,
      name: Option<&str>,
      annotation: Option<&str>,
      rules: PartitionRules,
    ) -> AlignmentItem {
      AlignmentItem {
        name: name.map(self::name),
        annotation: annotation.map(PathBuf::from),
        partitions: Some(rules),
        ..AlignmentItem::from_path(path)
      }
    }
  }
}
