#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{GtrModel, GtrModelName};
  use crate::partition::resolve::{AlignmentRules, RuleResolution, resolve_rules};
  use crate::partition::resolve_error::{LabelAxis, ResolveError, ResolveErrorKind, ResolveFix};
  use crate::partition::rules::{Axis, RuleSpec};
  use crate::progress::{RunWarning, RunWarningKind};
  use crate::test_utils::{RULES_GFF3, gff3_coding_view, partitions_summary};
  use helpers::{
    Fixture, HA, NA, PRESET, SLASH, alignment, cds, coding, codon, error_of, fallback, labels, named, names, noncoding,
    positions, resolve, run, sites,
  };
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::num::NonZeroUsize;

  #[rustfmt::skip]
  #[rstest]
  #[case::cds(vec![cds(Axis::Each)], "one partition per CDS, sorted by the first owned site by their first owned column, noncoding last; Z inside the longer Y gets none", indoc! {"
    1 X rule 1 cp 123 cds X sites 4-12
    2 Y rule 1 cp 123 cds Y sites 15-26
    3 noncoding rule - cp 123 cds - sites 1-3,13-14,27-30"})]
  #[case::codon_positions(vec![codon(Axis::Each)], "codon positions in the order 1, 2, 3, then noncoding, also when the first CDS X is on the minus strand and its lowest site 4 has codon position 3 (as the first CDS of mpox)", indoc! {"
    1 cp1 rule 1 cp 1 cds X,Y sites 6,9,12,15,18,21,24
    2 cp2 rule 1 cp 2 cds X,Y sites 5,8,11,16,19,22,25
    3 cp3 rule 1 cp 3 cds X,Y sites 4,7,10,17,20,23,26
    4 noncoding rule - cp 123 cds - sites 1-3,13-14,27-30"})]
  #[trace]
  fn test_resolve_rules_presets_give_todays_partitions(
    #[case] rules: Vec<RuleSpec>,
    #[case] oracle: &str,
    #[case] expected: &str,
  ) {
    let RuleResolution { partitions, warnings } = resolve(Fixture::Gff3(PRESET, 30), &rules).unwrap();
    assert_eq!(expected, partitions_summary(&partitions), "{oracle}");
    let warning = RunWarning {
      kind: RunWarningKind::CdsWithoutPartitionSites,
      message: "alignment 1: the partition rules make no partition for CDS Z: each of their sites is also covered by a \
                longer CDS, and the longest CDS that covers a site owns it."
        .to_owned(),
      names: vec!["Z".to_owned()],
    };
    assert_eq!(
      vec![warning],
      warnings,
      "a warning CdsWithoutPartitionSites about a CDS whose sites all belong to longer CDSs"
    );
  }

  #[test]
  fn test_resolve_rules_rest_takes_what_other_rules_leave() {
    let rules = vec![
      coding(labels(&[&["A"]]), None, positions(&[&[3]])),
      coding(labels(&[&["A"]]), None, Axis::Rest),
      cds(Axis::Rest),
    ];
    let RuleResolution { partitions, .. } = resolve(Fixture::Gff3(RULES_GFF3, 40), &rules).unwrap();
    let expected = indoc! {"
      1 A.cp12 rule 2 cp 12 cds A sites 3-4,6-7,9-10,12-13
      2 A.cp3 rule 1 cp 3 cds A sites 5,8,11,14
      3 other-cds rule 3 cp 123 cds C,D sites 17-25,28-30,34-36
      4 noncoding rule - cp 123 cds - sites 1-2,15-16,26-27,31-33,37-40"};
    assert_eq!(
      expected,
      partitions_summary(&partitions),
      "rest takes what other rules leave: A at 3, A at 1 and 2, every other CDS; A runs 3..14 forward (position 3 at \
       5, 8, 11, 14), C and D own the other coding sites, B lies inside A"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::cds_each(           vec![cds(Axis::Each)],                                                                     &["A", "C", "D", "noncoding"])]
  #[case::codon_each(         vec![codon(Axis::Each)],                                                                   &["cp1", "cp2", "cp3", "noncoding"])]
  #[case::cds_rest(           vec![cds(labels(&[&["A"]])), cds(Axis::Rest)],                                            &["A", "other-cds", "noncoding"])]
  #[case::cds_each_rest(      vec![cds(labels(&[&["A"]])), cds(Axis::EachRest)],                                        &["A", "C", "D", "noncoding"])]
  #[case::cds_list_of_two(    vec![cds(labels(&[&["A", "C"]])), cds(labels(&[&["D"]]))],                               &["A+C", "D", "noncoding"])]
  #[case::cds_blocks(         vec![cds(labels(&[&["A"], &["C", "D"]]))],                                                 &["A", "C+D", "noncoding"])]
  #[case::name_of_one_block(  vec![named("core", coding(labels(&[&["A", "C"]]), None, positions(&[&[1, 2], &[3]]))), cds(labels(&[&["D"]]))], &["core.cp12", "core.cp3", "D", "noncoding"])]
  #[case::name_of_blocks(     vec![named("x", cds(Axis::Each))],                                                         &["x.A", "x.C", "x.D", "noncoding"])]
  #[case::peptides_each(      vec![coding(labels(&[&["A"]]), Some(Axis::Each), Axis::All), cds(Axis::EachRest)],        &["A.p1", "A.p2", "A.rest", "C", "D", "noncoding"])]
  #[case::peptides_rest(      vec![coding(labels(&[&["A"]]), Some(labels(&[&["p1"]])), Axis::All), coding(labels(&[&["A"]]), Some(Axis::Rest), Axis::All), cds(Axis::EachRest)], &["A.p1", "A.rest", "C", "D", "noncoding"])]
  #[case::peptides_of_two(    vec![coding(labels(&[&["A"]]), Some(labels(&[&["p1", "p2"]])), Axis::All), coding(labels(&[&["A"]]), Some(Axis::Rest), Axis::All), cds(Axis::EachRest)], &["A.p1+p2", "A.rest", "C", "D", "noncoding"])]
  #[case::codon_blocks(       vec![codon(positions(&[&[1, 2], &[3]]))],                                                  &["cp12", "cp3", "noncoding"])]
  #[case::codon_block_of_all( vec![codon(positions(&[&[1, 2, 3]]))],                                                     &["coding", "noncoding"])]
  #[case::noncoding_rule(     vec![cds(Axis::Each), noncoding(None)],                                                    &["A", "C", "D", "noncoding"])]
  #[case::unnamed_site_rule(  vec![sites(&["1-2"]), cds(Axis::Each)],                                                    &["-", "A", "C", "D", "noncoding"])]
  #[case::named_fallback(     vec![cds(labels(&[&["A"]])), named("other", fallback())],                                 &["A", "other"])]
  #[trace]
  fn test_resolve_rules_names(#[case] rules: Vec<RuleSpec>, #[case] expected: &[&str]) {
    let resolution = resolve(Fixture::Gff3(RULES_GFF3, 40), &rules).unwrap();
    assert_eq!(expected.to_vec(), names(&resolution), "generated names in partition order");
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::overlap(Fixture::Gff3(RULES_GFF3, 40), vec![named("x", cds(labels(&[&["A"]]))), sites(&["10-12"]), cds(Axis::Rest)],
    error_of(ResolveErrorKind::Overlap, Some(2), None,
      "alignment 1: partition rules 1 ('x') and 2 both select site 10 (CDS 'A', codon position 2)"))]
  #[case::unknown_cds(Fixture::Gff3(RULES_GFF3, 40), vec![cds(labels(&[&["a"]])), cds(Axis::Rest)],
    error_of(ResolveErrorKind::UnknownLabel, Some(1), Some(ResolveFix::ReplaceLabel { axis: LabelAxis::Cds, label: "a".to_owned(), suggestion: "A".to_owned() }),
      "alignment 1, partition rule 1: CDS 'a' is not in annotation.gff3; did you mean 'A'? The file has 4 CDSs: A, B, C, and 1 more"))]
  #[case::gene_name(Fixture::Gff3(RULES_GFF3, 40), vec![cds(labels(&[&["gA"]])), cds(Axis::Rest)],
    error_of(ResolveErrorKind::UnknownLabel, Some(1), Some(ResolveFix::ReplaceLabel { axis: LabelAxis::Cds, label: "gA".to_owned(), suggestion: "A".to_owned() }),
      "alignment 1, partition rule 1: CDS 'gA' is not in annotation.gff3; 'gA' is a gene, and its CDS is 'A'. The file has 4 CDSs: A, B, C, and 1 more"))]
  #[case::rejected_cds(Fixture::Gff3(RULES_GFF3, 40), vec![cds(labels(&[&["Bad"]])), cds(Axis::Rest)],
    error_of(ResolveErrorKind::RejectedCds, Some(1), None,
      "alignment 1, partition rule 1: CDS 'Bad' of annotation.gff3 has no sites, because the annotation reader left it out: the coding length 4 is not divisible by 3; correct the coordinates, or mark a CDS that ends inside a codon as partial at its 3' end (partial=true, and end_range on its 3' row, start_range on the minus strand)"))]
  #[case::cds_without_sites(Fixture::Gff3(RULES_GFF3, 40), vec![cds(labels(&[&["B"]])), fallback()],
    error_of(ResolveErrorKind::CdsWithoutSites, Some(1), None,
      "alignment 1, partition rule 1: CDS 'B' owns no site, because the longer CDS 'A' owns all of them"))]
  #[case::empty_rule(Fixture::Gff3(RULES_GFF3, 40), vec![cds(Axis::Each), noncoding(Some(&["3-14"]))],
    error_of(ResolveErrorKind::EmptyRule, Some(2), None,
      "alignment 1, partition rule 2: the rule selects no site"))]
  #[case::unnamed_block(Fixture::Gff3(RULES_GFF3, 40), vec![cds(labels(&[&["A", "B", "C", "D"]]))],
    error_of(ResolveErrorKind::UnnamedBlock, Some(1), Some(ResolveFix::NameRule),
      "alignment 1, partition rule 1: the block [A, B, C, D] has 4 CDSs, but the labels of a block make the partition name only up to 3: give the rule a `name`, or split the block"))]
  #[case::slash_in_label(Fixture::Gff3(SLASH, 12), vec![cds(labels(&[&["S/1"]]))],
    error_of(ResolveErrorKind::InvalidName, Some(1), Some(ResolveFix::NameRule),
      "alignment 1, partition rule 1: the CDS label 'S/1' makes the partition name 'S/1', which is not valid, because it contains '/', which separates the alignment label from the partition name: give the rule a `name`, which replaces the CDS label in the partition name"))]
  #[case::repeated_rule_name(Fixture::Gff3(RULES_GFF3, 40), vec![named("x", cds(labels(&[&["A"]]))), named("x", cds(Axis::Rest))],
    error_of(ResolveErrorKind::RepeatedRuleName, Some(2), None,
      "alignment 1: partition rules 1 and 2 have the same name 'x', but the rule names of an alignment must differ"))]
  #[case::repeated_name(Fixture::Gff3(RULES_GFF3, 40), vec![cds(Axis::Each), named("noncoding", sites(&["1-2"]))],
    error_of(ResolveErrorKind::RepeatedName, Some(2), None,
      "alignment 1: two partitions have the name 'noncoding', from partition rule 2 ('noncoding') and from the non-coding sites that no rule selects: give the rules names that differ"))]
  #[case::too_few_partitions(Fixture::Gff3(RULES_GFF3, 40), vec![fallback()],
    error_of(ResolveErrorKind::TooFewPartitions, None, None,
      "alignment 1: the run has only 1 partition, but an alignment with partition rules needs a run with at least 2 partitions; for one partition, leave out `partitions`"))]
  #[case::partial_rest(Fixture::Gff3(RULES_GFF3, 40), vec![coding(labels(&[&["A"]]), None, positions(&[&[3]])), cds(Axis::Rest)],
    error_of(ResolveErrorKind::PartialRest, Some(2), None,
      "alignment 1, partition rule 2: partition rule 1 selects CDS 'A' at only 4 of its 12 sites in this rule, so the 'rest' of this rule can neither take CDS 'A' nor leave it out: select its other 8 sites in another rule"))]
  #[case::uncovered_coding(Fixture::Gff3(RULES_GFF3, 40), vec![named("x", cds(labels(&[&["A"]])))],
    error_of(ResolveErrorKind::UncoveredSites, None, Some(ResolveFix::AddCdsRest),
      "alignment 1: no partition rule selects 15 coding sites, the first at 17 (CDS 'C', codon position 3): add a rule for them, or 'cds: rest'"))]
  #[case::uncovered_coding_without_resolving_fix(Fixture::Gff3(RULES_GFF3, 40), vec![coding(labels(&[&["A"]]), None, positions(&[&[3]]))],
    error_of(ResolveErrorKind::UncoveredSites, None, None,
      "alignment 1: no partition rule selects 23 coding sites, the first at 3 (CDS 'A', codon position 1): add a rule for them"))]
  #[case::uncovered_sites(Fixture::None(40), vec![sites(&["1-30"])],
    error_of(ResolveErrorKind::UncoveredSites, None, None,
      "alignment 1: no partition rule selects 10 sites, the first at 31: add a rule for them, or a rule without selecting keys, which takes the remaining sites"))]
  #[case::peptide_missing(Fixture::Gff3(RULES_GFF3, 40), vec![coding(labels(&[&["A", "D"]]), Some(labels(&[&["p1"]])), Axis::All), fallback()],
    error_of(ResolveErrorKind::UnknownLabel, Some(1), None,
      "alignment 1, partition rule 1: CDS 'D' has no peptide 'p1'. CDS 'D' has no peptides"))]
  #[case::peptide_typo(Fixture::Gff3(RULES_GFF3, 40), vec![coding(labels(&[&["A"]]), Some(labels(&[&["P1"]])), Axis::All), fallback()],
    error_of(ResolveErrorKind::UnknownLabel, Some(1), Some(ResolveFix::ReplaceLabel { axis: LabelAxis::Peptides, label: "P1".to_owned(), suggestion: "p1".to_owned() }),
      "alignment 1, partition rule 1: CDS 'A' has no peptide 'P1'; did you mean 'p1'? CDS 'A' has 2 peptides: p1, p2"))]
  #[case::two_rest_axes(Fixture::Gff3(RULES_GFF3, 40), vec![coding(Axis::Rest, None, Axis::Rest)],
    error_of(ResolveErrorKind::RuleForm, Some(1), None,
      "alignment 1, partition rule 1: the rule takes 'rest' or 'each-rest' on cds and codon_positions, but only one axis of a rule can take the values that other rules leave"))]
  #[case::two_fallbacks(Fixture::Gff3(RULES_GFF3, 40), vec![fallback(), cds(Axis::Each), fallback()],
    error_of(ResolveErrorKind::RuleForm, Some(3), None,
      "alignment 1: partition rules 1 and 3 both have no selecting key, but only one rule of an alignment can take the sites that the other rules leave"))]
  #[case::reading_frame_cds(Fixture::ReadingFrame(1, 12), vec![cds(Axis::Each)],
    error_of(ResolveErrorKind::RuleForm, Some(1), None,
      "alignment 1, partition rule 1: with `reading_frame`, the alignment is one CDS without a label and without peptides, so a rule takes only `cds: all` and no `peptides`"))]
  #[case::coding_without_cds(Fixture::None(40), vec![cds(Axis::Each)],
    error_of(ResolveErrorKind::RuleForm, Some(1), None,
      "alignment 1, partition rule 1: the rule selects sites by CDS, but the alignment has no `annotation` and no `reading_frame` that defines its CDSs: add one of them, or select the sites with `sites`"))]
  #[case::range_past_end(Fixture::None(40), vec![sites(&["30-41"]), fallback()],
    error_of(ResolveErrorKind::RuleForm, Some(1), None,
      "alignment 1, partition rule 1: the site range '30-41' ends after the last site 40 of the alignment"))]
  #[case::typo_before_uncovered_sites_and_empty_rule(Fixture::Gff3(RULES_GFF3, 40), vec![coding(labels(&[&["a"]]), None, positions(&[&[1, 2]])), coding(labels(&[&["A"]]), None, positions(&[&[3]])), cds(labels(&[&["C"]]))],
    error_of(ResolveErrorKind::UnknownLabel, Some(1), Some(ResolveFix::ReplaceLabel { axis: LabelAxis::Cds, label: "a".to_owned(), suggestion: "A".to_owned() }),
      "alignment 1, partition rule 1: CDS 'a' is not in annotation.gff3; did you mean 'A'? The file has 4 CDSs: A, B, C, and 1 more"))]
  #[trace]
  fn test_resolve_rules_errors(#[case] fixture: Fixture, #[case] rules: Vec<RuleSpec>, #[case] expected: ResolveError) {
    let report = resolve(fixture, &rules).unwrap_err();
    assert_eq!(
      Some(&expected),
      report.downcast_ref::<ResolveError>(),
      "first error in the order: rule forms, annotation, labels, rest values, uncovered sites, then overlaps, empty \
       rules, blocks, names and the partition count"
    );
  }

  #[test]
  fn test_resolve_rules_items_resolve_labels_against_their_own_annotation() {
    let ha = gff3_coding_view(HA, 12, &alignment(1, Some("ha")));
    let na = gff3_coding_view(NA, 12, &alignment(2, Some("na")));
    let ha_rules = vec![cds(Axis::Each)];
    let na_rules = vec![cds(labels(&[&["NA"]]))];
    let items = vec![
      AlignmentRules {
        alignment: alignment(1, Some("ha")),
        length: 12,
        coding: Some(&ha),
        rules: Some(&ha_rules),
      },
      AlignmentRules {
        alignment: alignment(2, Some("na")),
        length: 12,
        coding: Some(&na),
        rules: Some(&na_rules),
      },
      AlignmentRules {
        alignment: alignment(3, None),
        length: 5,
        coding: None,
        rules: None,
      },
      AlignmentRules {
        alignment: alignment(4, Some("ref")),
        length: 4,
        coding: None,
        rules: None,
      },
    ];
    let RuleResolution { partitions, .. } = resolve_rules(&items, &run()).unwrap();
    let expected = indoc! {"
      1 ha/HA rule 1 cp 123 cds HA sites 1-9
      2 ha/noncoding rule - cp 123 cds - sites 10-12
      3 na/NA rule 1 cp 123 cds NA sites 4-12
      4 na/noncoding rule - cp 123 cds - sites 1-3
      5 3 rule - cp - cds - sites 1-5
      6 ref rule - cp - cds - sites 1-4"};
    assert_eq!(
      expected,
      partitions_summary(&partitions),
      "full names carry the alignment label in a run of several items; the full name of a whole-file partition is \
       its alignment label, the item number without an item name (S4)"
    );
  }

  #[test]
  fn test_resolve_rules_items_reject_a_label_of_another_annotation() {
    let ha = gff3_coding_view(HA, 12, &alignment(1, Some("ha")));
    let na = gff3_coding_view(NA, 12, &alignment(2, Some("na")));
    let ha_rules = vec![cds(Axis::Each)];
    let na_rules = vec![cds(labels(&[&["HA"]])), fallback()];
    let items = vec![
      AlignmentRules {
        alignment: alignment(1, Some("ha")),
        length: 12,
        coding: Some(&ha),
        rules: Some(&ha_rules),
      },
      AlignmentRules {
        alignment: alignment(2, Some("na")),
        length: 12,
        coding: Some(&na),
        rules: Some(&na_rules),
      },
    ];
    let report = resolve_rules(&items, &run()).unwrap_err();
    let expected = error_of(
      ResolveErrorKind::UnknownLabel,
      Some(1),
      Some(ResolveFix::ReplaceLabel {
        axis: LabelAxis::Cds,
        label: "HA".to_owned(),
        suggestion: "NA".to_owned(),
      }),
      "alignment 2 ('na'), partition rule 1: CDS 'HA' is not in annotation.gff3; did you mean 'NA'? The file has 1 CDS: NA",
    );
    assert_eq!(
      Some(&ResolveError {
        alignment: 2,
        ..expected
      }),
      report.downcast_ref::<ResolveError>(),
      "each item resolves labels against its own annotation"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::frame_1(1, indoc! {"
    1 cp12 rule 1 cp 12 cds - sites 1-2,4-5,7-8
    2 cp3 rule 1 cp 3 cds - sites 3,6,9"})]
  #[case::frame_2(2, indoc! {"
    1 cp12 rule 1 cp 12 cds - sites 2-3,5-6,8-9
    2 cp3 rule 1 cp 3 cds - sites 4,7
    3 noncoding rule - cp 123 cds - sites 1"})]
  #[trace]
  fn test_resolve_rules_reading_frame(#[case] frame: usize, #[case] expected: &str) {
    let rules = vec![codon(positions(&[&[1, 2], &[3]]))];
    let RuleResolution { partitions, .. } = resolve(Fixture::ReadingFrame(frame, 9), &rules).unwrap();
    assert_eq!(
      expected,
      partitions_summary(&partitions),
      "reading frame f: codon position ((s - f) mod 3) + 1 for s >= f, sites before f non-coding; SRD06 gives cp12 and cp3"
    );
  }

  #[test]
  fn test_resolve_rules_models_inherit_the_run_values() {
    let jc69 = GtrModel::from(GtrModelName::JC69);
    let rules = vec![
      RuleSpec {
        model: Some(jc69.clone()),
        gamma_categories: NonZeroUsize::new(4),
        ..cds(labels(&[&["A"]]))
      },
      RuleSpec {
        gamma_categories: NonZeroUsize::new(1),
        ..cds(Axis::Rest)
      },
    ];
    let RuleResolution { partitions, .. } = resolve(Fixture::Gff3(RULES_GFF3, 40), &rules).unwrap();
    let actual = partitions
      .iter()
      .map(|partition| {
        (
          partition.layout.name.clone().unwrap(),
          partition.model.clone(),
          partition.gamma_categories.get(),
        )
      })
      .collect::<Vec<_>>();
    let expected = vec![
      ("A".to_owned(), jc69, 4),
      ("other-cds".to_owned(), GtrModel::Infer, 1),
      ("noncoding".to_owned(), GtrModel::Infer, 2),
    ];
    assert_eq!(
      expected, actual,
      "model inheritance: a rule's model and K replace the run values (infer, K = 2); the automatic noncoding takes the run values"
    );
  }

  mod helpers {
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::coding::{CodingView, reading_frame_view};
    use crate::partition::resolve::{AlignmentLabel, AlignmentRules, RuleResolution, RunDefaults, resolve_rules};
    use crate::partition::resolve_error::{ResolveError, ResolveErrorKind, ResolveFix};
    use crate::partition::rules::{Axis, CodonPosition, RuleSelection, RuleSpec};
    use crate::test_utils::gff3_coding_view;
    use eyre::Report;
    use indoc::indoc;
    use std::num::NonZeroUsize;

    pub(crate) const PRESET: &str = indoc! {"
      ##gff-version 3
      ##sequence-region s 1 30
      s  .  CDS  4   12  .  -  0  Name=X
      s  .  CDS  15  26  .  +  0  Name=Y
      s  .  CDS  18  23  .  +  0  Name=Z
    "};

    pub(crate) const SLASH: &str = indoc! {"
      ##gff-version 3
      ##sequence-region s 1 12
      s  .  CDS  1  9  .  +  0  Name=S/1
    "};

    pub(crate) const HA: &str = indoc! {"
      ##gff-version 3
      ##sequence-region ha 1 12
      ha  .  CDS  1  9  .  +  0  Name=HA
    "};

    pub(crate) const NA: &str = indoc! {"
      ##gff-version 3
      ##sequence-region na 1 12
      na  .  CDS  4  12  .  +  0  Name=NA
    "};

    #[derive(Clone, Copy, Debug)]
    pub(crate) enum Fixture {
      Gff3(&'static str, usize),
      ReadingFrame(usize, usize),
      None(usize),
    }

    pub(crate) fn resolve(fixture: Fixture, rules: &[RuleSpec]) -> Result<RuleResolution, Report> {
      let label = alignment(1, None);
      let (view, length): (Option<CodingView>, usize) = match fixture {
        Fixture::Gff3(text, length) => (Some(gff3_coding_view(text, length, &label)), length),
        Fixture::ReadingFrame(frame, length) => (
          Some(reading_frame_view(NonZeroUsize::new(frame).unwrap(), length)),
          length,
        ),
        Fixture::None(length) => (None, length),
      };
      resolve_rules(
        &[AlignmentRules {
          alignment: label,
          length,
          coding: view.as_ref(),
          rules: Some(rules),
        }],
        &run(),
      )
    }

    pub(crate) fn run() -> RunDefaults {
      RunDefaults {
        model: GtrModel::Infer,
        gamma_categories: NonZeroUsize::new(2).unwrap(),
        alphabet: None,
      }
    }

    pub(crate) fn alignment(number: usize, name: Option<&str>) -> AlignmentLabel {
      AlignmentLabel {
        number,
        name: name.map(str::to_owned),
      }
    }

    pub(crate) fn names(resolution: &RuleResolution) -> Vec<&str> {
      resolution
        .partitions
        .iter()
        .map(|partition| partition.layout.name.as_deref().unwrap_or("-"))
        .collect()
    }

    pub(crate) fn error_of(
      kind: ResolveErrorKind,
      rule: Option<usize>,
      fix: Option<ResolveFix>,
      message: &str,
    ) -> ResolveError {
      ResolveError {
        alignment: 1,
        rule,
        kind,
        fix,
        message: message.to_owned(),
      }
    }

    pub(crate) fn coding(
      cds: Axis<String>,
      peptides: Option<Axis<String>>,
      codon_positions: Axis<CodonPosition>,
    ) -> RuleSpec {
      rule(RuleSelection::Coding {
        cds,
        peptides,
        codon_positions,
        sites: None,
      })
    }

    pub(crate) fn cds(axis: Axis<String>) -> RuleSpec {
      coding(axis, None, Axis::All)
    }

    pub(crate) fn codon(axis: Axis<CodonPosition>) -> RuleSpec {
      coding(Axis::All, None, axis)
    }

    pub(crate) fn sites(ranges: &[&str]) -> RuleSpec {
      rule(RuleSelection::Sites(
        ranges.iter().map(|range| range.parse().unwrap()).collect(),
      ))
    }

    pub(crate) fn noncoding(ranges: Option<&[&str]>) -> RuleSpec {
      rule(RuleSelection::Noncoding {
        sites: ranges.map(|ranges| ranges.iter().map(|range| range.parse().unwrap()).collect()),
      })
    }

    pub(crate) fn fallback() -> RuleSpec {
      rule(RuleSelection::Fallback)
    }

    pub(crate) fn named(name: &str, rule: RuleSpec) -> RuleSpec {
      RuleSpec {
        name: Some(name.to_owned().try_into().unwrap()),
        ..rule
      }
    }

    pub(crate) fn labels(blocks: &[&[&str]]) -> Axis<String> {
      Axis::Blocks(
        blocks
          .iter()
          .map(|block| block.iter().map(|label| (*label).to_owned()).collect())
          .collect(),
      )
    }

    pub(crate) fn positions(blocks: &[&[u8]]) -> Axis<CodonPosition> {
      Axis::Blocks(
        blocks
          .iter()
          .map(|block| block.iter().map(|position| (*position).try_into().unwrap()).collect())
          .collect(),
      )
    }

    fn rule(selection: RuleSelection) -> RuleSpec {
      RuleSpec {
        name: None,
        selection,
        model: None,
        gamma_categories: None,
      }
    }
  }
}
