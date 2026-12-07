#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::ShareGroupOutput;
  use crate::gtr::infer_gtr::common::{
    GtrSharing, InferGtrOptions, InferGtrResult, infer_gtr_from_counts, infer_gtr_group,
  };
  use crate::gtr::shared_params::{SharedParam, SharedParams};
  use crate::partition::share::{
    ShareError, ShareErrorKind, ShareGroupSpec, ShareSpec, default_share_groups, document_share_groups,
    infer_gtr_in_groups, share_groups,
  };
  use crate::pretty_assert_ulps_eq;
  use crate::progress::NoopProgress;
  use crate::test_utils::{changing_counts, changing_other_counts};
  use eyre::Report;
  use helpers::{
    CDS_X_CODON, Fixture, PartitionSpec, TWO_GENES_PER_FILE, fit_values, given, group_summaries, output, partitions,
  };
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::assert_error;

  #[rustfmt::skip]
  #[rstest]
  #[case::preset_cds(          Fixture::PresetCds,         vec!["[0, 1, 2, 3] exchange-rates frequencies gamma-shape (default: codon positions 1, 2 and 3 of alignment 'sc2')"])]
  #[case::preset_codon(        Fixture::PresetCodon,       vec![])]
  #[case::cds_x_codon(         Fixture::CdsXCodon,         vec!["[0, 2] exchange-rates frequencies gamma-shape (default: codon positions 1 and 2 of alignment 'sc2')", "[1, 3] exchange-rates frequencies gamma-shape (default: codon position 3 of alignment 'sc2')"])]
  #[case::one_without_k(       Fixture::KValues441,        vec!["[0, 1, 2] exchange-rates frequencies (default: codon positions 1, 2 and 3 of alignment 'sc2')"])]
  #[case::one_infer_partition( Fixture::OneInfer,          vec![])]
  #[case::site_rules(          Fixture::SiteRules,         vec![])]
  #[case::per_alignment(       Fixture::TwoGenesPerFile,   vec!["[0, 1] exchange-rates frequencies gamma-shape (default: codon positions 1, 2 and 3 of alignment 'ha')", "[2, 3] exchange-rates frequencies gamma-shape (default: codon positions 1, 2 and 3 of alignment 'na')"])]
  #[trace]
  fn test_share_default_groups(#[case] fixture: Fixture, #[case] expected: Vec<&str>) {
    let partitions = partitions(fixture);
    let actual = group_summaries(&default_share_groups(&partitions));
    assert_eq!(
      expected, actual,
      "S6 default: per alignment, the infer partitions with one codon-position set share W and pi, and alpha when each member has K >= 2; a group needs 2 or more members"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::full_names(        &CDS_X_CODON,         given(Some(&["ORF1ab.cp3", "S.cp3"]), &[SharedParam::Frequencies]), "[1, 3] frequencies (--shared-params group 1)")]
  #[case::rule_name(         &CDS_X_CODON,         given(Some(&["ORF1ab"]), &[SharedParam::ExchangeRates]),            "[0, 1] exchange-rates (--shared-params group 1)")]
  #[case::every_inferred(    &CDS_X_CODON,         given(None, &[SharedParam::GammaShape]),                            "[0, 1, 2, 3] gamma-shape (--shared-params group 1)")]
  #[case::alignment_label(   &TWO_GENES_PER_FILE,  given(Some(&["na"]), &[SharedParam::ExchangeRates]),               "[2, 3] exchange-rates (--shared-params group 1)")]
  #[case::rule_of_alignment( &TWO_GENES_PER_FILE,  given(Some(&["ha/genes"]), &[SharedParam::Frequencies]),           "[0, 1] frequencies (--shared-params group 1)")]
  #[trace]
  fn test_share_given_group_members(
    #[case] specs: &'static [PartitionSpec],
    #[case] group: ShareGroupSpec,
    #[case] expected: &str,
  ) -> Result<(), ShareError> {
    let groups = share_groups(&ShareSpec::Groups(vec![group]), &partitions(Fixture::Specs(specs)))?;
    assert_eq!(
      vec![expected],
      group_summaries(&groups),
      "S6 member references: a full partition name, an alignment label (every partition of the item) or a rule name (`<alignment label>/<rule name>` with two or more items); `partitions` left out means every infer partition"
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::no_params(        vec![given(Some(&["S.cp3", "ORF1ab.cp3"]), &[])],                                                        ShareErrorKind::NoParams,              "--shared-params group 1 has an empty `params` list: list exchange-rates, frequencies or gamma-shape")]
  #[case::inferred_not_alone(vec![given(Some(&["S.cp3", "ORF1ab.cp3"]), &[SharedParam::Frequencies]), given(None, &[SharedParam::GammaShape])], ShareErrorKind::InferredGroupNotAlone, "--shared-params group 2 leaves out `partitions`, so it holds every partition whose model is infer, but --shared-params has 2 groups: a group without `partitions` must be the only one")]
  #[case::unknown(          vec![given(Some(&["S.cp3", "E"]), &[SharedParam::Frequencies])],                                       ShareErrorKind::UnknownReference,      "--shared-params group 1 names 'E', which is no partition name, alignment label or partition rule name of the run; the partitions are 'ORF1ab.cp12', 'ORF1ab.cp3', 'S.cp12', and 2 more")]
  #[case::too_few(          vec![given(Some(&["S.cp3", "S.cp3"]), &[SharedParam::Frequencies])],                                    ShareErrorKind::TooFewMembers,         "--shared-params group 1 holds 1 partition, but a share group needs 2 or more")]
  #[case::not_inferred(     vec![given(Some(&["S.cp3", "noncoding"]), &[SharedParam::ExchangeRates])],                              ShareErrorKind::NotInferred,           "--shared-params group 1 shares exchange-rates or frequencies, which only partitions whose model is infer fit, but 'noncoding' has the model jc69")]
  #[case::no_rate_variation(vec![given(Some(&["S.cp3", "noncoding"]), &[SharedParam::GammaShape])],                                 ShareErrorKind::NoRateVariation,       "--shared-params group 1 shares gamma-shape, which needs 2 or more gamma rate categories on every member, but 'noncoding' has 1 category")]
  #[case::overlap(          vec![given(Some(&["ORF1ab"]), &[SharedParam::Frequencies]), given(Some(&["ORF1ab.cp3", "S.cp3"]), &[SharedParam::Frequencies])], ShareErrorKind::Overlap, "'ORF1ab.cp3' is in --shared-params groups 1 and 2, but a partition belongs to one share group at most")]
  #[trace]
  fn test_share_given_groups_reject(
    #[case] groups: Vec<ShareGroupSpec>,
    #[case] kind: ShareErrorKind,
    #[case] message: &str,
  ) {
    let actual = share_groups(&ShareSpec::Groups(groups), &partitions(Fixture::CdsXCodon));
    let expected = (kind, message.to_owned());
    assert_eq!(
      Some(expected),
      actual.err().map(|error| (error.kind, error.message)),
      "S6 rules of explicit groups"
    );
  }

  #[test]
  fn test_share_given_groups_accept_a_named_model_member_that_shares_only_the_gamma_shape() -> Result<(), ShareError> {
    let groups = share_groups(
      &ShareSpec::Groups(vec![given(Some(&["S.cp3", "ORF1ab.cp3"]), &[SharedParam::GammaShape])]),
      &partitions(Fixture::MixedModelsK4),
    )?;
    assert_eq!(
      vec!["[1, 3] gamma-shape (--shared-params group 1)"],
      group_summaries(&groups),
      "S6: gamma-shape needs K >= 2 on every member and may mix models"
    );
    Ok(())
  }

  #[test]
  fn test_share_reference_to_a_rule_and_a_partition_of_one_name_is_ambiguous() {
    let actual = share_groups(
      &ShareSpec::Groups(vec![given(Some(&["ORF1ab"]), &[SharedParam::Frequencies])]),
      &partitions(Fixture::RuleBesideCds),
    );
    let expected = (
      ShareErrorKind::AmbiguousReference,
      "--shared-params group 1 names 'ORF1ab', which is the partition 'ORF1ab' ('ORF1ab') and the partition rule \
       'ORF1ab' ('ORF1ab.cp12', 'ORF1ab.cp3'), with different partitions: rename the partition rule or the alignment"
        .to_owned(),
    );
    assert_eq!(
      Some(expected),
      actual.err().map(|error| (error.kind, error.message)),
      "S6: a reference that matches two of the kinds with different partition sets names both"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::default(ShareSpec::Default, 2)]
  #[case::none(   ShareSpec::None,    0)]
  #[trace]
  fn test_share_given_groups_replace_every_default_group(#[case] spec: ShareSpec, #[case] expected: usize) -> Result<(), ShareError> {
    let actual = share_groups(&spec, &partitions(Fixture::CdsXCodon))?.len();
    assert_eq!(expected, actual, "S6: `none` replaces the default groups, which are one per codon block of CDS x codon");
    Ok(())
  }

  #[test]
  fn test_share_document_groups_pass_through() -> Result<(), Report> {
    let groups = vec![
      output(&[1, 2], &[SharedParam::ExchangeRates]),
      output(&[4, 3], &[SharedParam::GammaShape]),
    ];
    let actual = document_share_groups(&groups, 4)?;
    assert_eq!(
      vec![
        "[0, 1] exchange-rates (group 1 of the model document)",
        "[2, 3] gamma-shape (group 2 of the model document)"
      ],
      group_summaries(&actual),
      "S6: the groups of a model document name partitions by number and pass through unchanged"
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::number_out_of_range(vec![output(&[1, 5], &[SharedParam::Frequencies])],                                                "Group 1 of the `shared_params` of the model document names partition 5, but the document has 4 partitions")]
  #[case::repeated_number(    vec![output(&[2, 2], &[SharedParam::Frequencies])],                                                "Group 1 of the `shared_params` of the model document has 1 distinct partition, but a share group needs 2 or more")]
  #[case::empty_params(       vec![output(&[1, 2], &[])],                                                                       "Group 1 of the `shared_params` of the model document has an empty `params` list: a share group shares one or more parameters")]
  #[case::overlap(            vec![output(&[1, 2], &[SharedParam::Frequencies]), output(&[2, 3], &[SharedParam::Frequencies])], "Partition 2 is in groups 1 and 2 of the `shared_params` of the model document, but a partition belongs to one share group at most")]
  #[trace]
  fn test_share_document_groups_reject(#[case] groups: Vec<ShareGroupOutput>, #[case] expected: &str) {
    assert_error!(document_share_groups(&groups, 4), expected);
  }

  #[test]
  fn test_share_rate_matrix_groups_fit_like_each_group_alone() -> Result<(), Report> {
    let options = InferGtrOptions::default();
    let share_all = SharedParams {
      exchange_rates: true,
      frequencies: true,
      gamma_shape: false,
    };
    let (first, second) = (changing_counts(), changing_other_counts());
    let counts = [&first, &second, &second, &first, &second];
    let groups = share_groups(
      &ShareSpec::Groups(vec![
        given(Some(&["ORF1ab.cp12", "ORF1ab.cp3"]), &share_all.params()),
        given(Some(&["S.cp12", "S.cp3"]), &share_all.params()),
      ]),
      &partitions(Fixture::AllInfer),
    )?;

    let actual = infer_gtr_in_groups(
      &counts.iter().copied().enumerate().collect_vec(),
      &groups,
      &options,
      &NoopProgress,
    )?;

    let sharing = GtrSharing {
      exchange_rates: true,
      frequencies: true,
    };
    let expected: Vec<InferGtrResult> = [
      infer_gtr_group(&[&first, &second], sharing, &options, &NoopProgress)?,
      infer_gtr_group(&[&second, &first], sharing, &options, &NoopProgress)?,
      vec![infer_gtr_from_counts(&second, &options, &NoopProgress)?],
    ]
    .concat();
    assert_eq!(
      (0..5).collect_vec(),
      actual.iter().map(|(index, _)| *index).collect_vec()
    );
    pretty_assert_ulps_eq!(
      &fit_values(expected.iter()),
      &fit_values(actual.iter().map(|(_, result)| result)),
      epsilon = 1e-12
    );
    Ok(())
  }

  mod helpers {
    use crate::gtr::get_gtr::{GtrModel, GtrModelName, ShareGroupOutput};
    use crate::gtr::infer_gtr::common::InferGtrResult;
    use crate::gtr::shared_params::{SharedParam, SharedParams};
    use crate::partition::resolve::{PartitionLayout, PartitionOrigin, PartitionPlan, RuleRef};
    use crate::partition::rules::CodonPosition;
    use crate::partition::share::{ShareGroup, ShareGroupSpec};
    use itertools::Itertools;
    use ndarray::Array1;
    use std::num::NonZeroUsize;

    #[derive(Clone, Copy, Debug)]
    pub(crate) struct PartitionSpec {
      pub(crate) name: &'static str,
      pub(crate) alignment: (usize, &'static str),
      pub(crate) rule: Option<(usize, Option<&'static str>)>,
      pub(crate) codon_positions: Option<&'static [u8]>,
      pub(crate) jc69: bool,
      pub(crate) gamma_categories: usize,
    }

    const SC2: (usize, &str) = (1, "sc2");

    const fn coding(
      name: &'static str,
      rule: (usize, Option<&'static str>),
      codon_positions: &'static [u8],
    ) -> PartitionSpec {
      PartitionSpec {
        name,
        alignment: SC2,
        rule: Some(rule),
        codon_positions: Some(codon_positions),
        jc69: false,
        gamma_categories: 4,
      }
    }

    const ALL_POSITIONS: &[u8] = &[1, 2, 3];

    const NONCODING: PartitionSpec = PartitionSpec {
      rule: None,
      ..coding("noncoding", (0, None), ALL_POSITIONS)
    };

    pub(crate) const CDS_X_CODON: [PartitionSpec; 5] = [
      coding("ORF1ab.cp12", (1, Some("ORF1ab")), &[1, 2]),
      coding("ORF1ab.cp3", (1, Some("ORF1ab")), &[3]),
      coding("S.cp12", (2, None), &[1, 2]),
      coding("S.cp3", (2, None), &[3]),
      PartitionSpec {
        jc69: true,
        gamma_categories: 1,
        ..NONCODING
      },
    ];

    #[derive(Clone, Copy, Debug)]
    pub(crate) enum Fixture {
      PresetCds,
      PresetCodon,
      CdsXCodon,
      KValues441,
      OneInfer,
      SiteRules,
      TwoGenesPerFile,
      MixedModelsK4,
      RuleBesideCds,
      AllInfer,
      Specs(&'static [PartitionSpec]),
    }

    pub(crate) fn partitions(fixture: Fixture) -> Vec<PartitionPlan> {
      let cds = |name| coding(name, (1, None), ALL_POSITIONS);
      let specs = match fixture {
        Fixture::PresetCds => vec![cds("ORF1ab"), cds("S"), cds("N"), NONCODING],
        Fixture::PresetCodon => vec![
          coding("cp1", (1, None), &[1]),
          coding("cp2", (1, None), &[2]),
          coding("cp3", (1, None), &[3]),
        ],
        Fixture::CdsXCodon => CDS_X_CODON.to_vec(),
        Fixture::KValues441 => vec![
          cds("ORF1ab"),
          cds("S"),
          PartitionSpec {
            gamma_categories: 1,
            ..cds("N")
          },
        ],
        Fixture::OneInfer => vec![cds("S"), PartitionSpec { jc69: true, ..cds("N") }],
        Fixture::SiteRules => vec![
          PartitionSpec {
            codon_positions: None,
            ..cds("a")
          },
          PartitionSpec {
            codon_positions: None,
            ..cds("b")
          },
        ],
        Fixture::TwoGenesPerFile => TWO_GENES_PER_FILE.to_vec(),
        Fixture::MixedModelsK4 => CDS_X_CODON
          .iter()
          .map(|spec| PartitionSpec {
            jc69: spec.name == "S.cp3",
            gamma_categories: 4,
            ..*spec
          })
          .collect(),
        Fixture::RuleBesideCds => vec![
          coding("ORF1ab.cp12", (1, Some("ORF1ab")), &[1, 2]),
          coding("ORF1ab.cp3", (1, Some("ORF1ab")), &[3]),
          coding("ORF1ab", (2, None), ALL_POSITIONS),
        ],
        Fixture::AllInfer => [&CDS_X_CODON[..4], &[NONCODING]].concat(),
        Fixture::Specs(specs) => specs.to_vec(),
      };
      specs.iter().zip(1..).map(|(spec, number)| plan(number, spec)).collect()
    }

    pub(crate) const TWO_GENES_PER_FILE: [PartitionSpec; 4] = [
      gene("ha/HA1", (1, "ha")),
      gene("ha/HA2", (1, "ha")),
      gene("na/NA1", (2, "na")),
      gene("na/NA2", (2, "na")),
    ];

    const fn gene(name: &'static str, alignment: (usize, &'static str)) -> PartitionSpec {
      PartitionSpec {
        alignment,
        ..coding(name, (1, Some("genes")), ALL_POSITIONS)
      }
    }

    pub(crate) fn output(partitions: &[usize], params: &[SharedParam]) -> ShareGroupOutput {
      ShareGroupOutput {
        partitions: partitions.to_vec(),
        params: params.to_vec(),
      }
    }

    pub(crate) fn given(partitions: Option<&[&str]>, params: &[SharedParam]) -> ShareGroupSpec {
      ShareGroupSpec {
        partitions: partitions.map(|names| names.iter().map(|name| (*name).to_owned()).collect()),
        params: SharedParams::from_params(params.iter().copied()),
      }
    }

    pub(crate) fn group_summaries(groups: &[ShareGroup]) -> Vec<String> {
      groups
        .iter()
        .map(|group| {
          format!(
            "{:?} {} ({})",
            group.members,
            group.params.params().iter().join(" "),
            group.reason.text()
          )
        })
        .collect()
    }

    pub(crate) fn fit_values<'a>(results: impl Iterator<Item = &'a InferGtrResult>) -> Array1<f64> {
      results
        .flat_map(|result| {
          result
            .W
            .iter()
            .chain(result.pi.iter())
            .copied()
            .chain([result.mu.value()])
            .collect_vec()
        })
        .collect()
    }

    fn plan(number: usize, spec: &PartitionSpec) -> PartitionPlan {
      let (alignment, alignment_name) = spec.alignment;
      PartitionPlan {
        layout: PartitionLayout {
          number,
          name: Some(spec.name.to_owned()),
          alignment,
          columns: vec![number - 1],
          origin: PartitionOrigin {
            alignment_name: Some(alignment_name.to_owned()),
            rule: spec.rule.map(|(number, name)| RuleRef {
              number,
              name: name.map(str::to_owned),
            }),
            codon_positions: spec.codon_positions.map(|positions| {
              positions
                .iter()
                .map(|&position| CodonPosition::try_from(position).unwrap())
                .collect()
            }),
            ..PartitionOrigin::default()
          },
        },
        model: if spec.jc69 {
          GtrModel::from(GtrModelName::JC69)
        } else {
          GtrModel::Infer
        },
        gamma_categories: NonZeroUsize::new(spec.gamma_categories).unwrap(),
      }
    }
  }
}
