#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::argument_error;
  use crate::commands::ancestral::args::{TreetimeAncestralArgs, TreetimeAncestralArgsRaw};
  use crate::commands::optimize::args::{TreetimeOptimizeArgs, TreetimeOptimizeArgsRaw};
  use crate::commands::shared::site_model::SiteModel;
  use crate::commands::timetree::args::{TreetimeTimetreeArgs, TreetimeTimetreeArgsRaw};
  use clap::Parser;
  use eyre::Report;
  use helpers::every_inferred;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::num::NonZeroUsize;
  use treetime::gtr::shared_params::SharedParams;
  use treetime::partition::share::{ShareGroupSpec, ShareSpec};

  const OPTIMIZE: [&str; 5] = ["optimize", "--tree", "t.nwk", "--alignment", "a.fasta"];
  const ANCESTRAL: [&str; 5] = ["ancestral", "--tree", "t.nwk", "--alignment", "a.fasta"];
  const TIMETREE: [&str; 7] = [
    "timetree",
    "--tree",
    "t.nwk",
    "--metadata",
    "m.tsv",
    "--alignment",
    "a.fasta",
  ];

  #[rustfmt::skip]
  #[rstest]
  #[case::no_rate_variation(&[],                          1)]
  #[case::one_category(     &["--gamma-categories", "1"], 1)]
  #[case::two_categories(   &["--gamma-categories", "2"], 2)]
  #[trace]
  fn test_optimize_gamma_categories(#[case] args: &[&str], #[case] categories: usize) -> Result<(), Report> {
    let raw = TreetimeOptimizeArgsRaw::try_parse_from([&OPTIMIZE[..], args].concat())?;
    let expected = SiteModel {
      gamma_categories: NonZeroUsize::new(categories).unwrap(),
      shared_params: ShareSpec::Default,
    };
    assert_eq!(expected, TreetimeOptimizeArgs::try_from(raw)?.sequences.site_model);
    Ok(())
  }

  #[test]
  fn test_zero_gamma_categories_is_a_parse_error() {
    let actual = TreetimeOptimizeArgsRaw::try_parse_from([&OPTIMIZE[..], &["--gamma-categories", "0"]].concat());
    assert_eq!(
      Some(clap::error::ErrorKind::ValueValidation),
      actual.err().map(|error| error.kind())
    );
  }

  #[test]
  fn test_ancestral_gamma_categories_reach_the_sequence_inputs() -> Result<(), Report> {
    let raw = TreetimeAncestralArgsRaw::try_parse_from([&ANCESTRAL[..], &["--gamma-categories", "4"]].concat())?;
    let actual = TreetimeAncestralArgs::try_from(raw)?.sequences.site_model;
    assert_eq!(
      SiteModel {
        gamma_categories: NonZeroUsize::new(4).unwrap(),
        shared_params: ShareSpec::Default,
      },
      actual
    );
    Ok(())
  }

  #[test]
  fn test_ancestral_gamma_categories_with_parsimony_is_an_argument_error() {
    let raw = TreetimeAncestralArgsRaw::try_parse_from(
      [
        &ANCESTRAL[..],
        &["--method-anc", "parsimony", "--gamma-categories", "4"],
      ]
      .concat(),
    )
    .unwrap();
    let expected = (
      "--gamma-categories applies only with --method-anc marginal: parsimony reconstruction uses no substitution \
       model"
        .to_owned(),
      vec!["gamma_categories".to_owned(), "method_anc".to_owned()],
    );
    assert_eq!(Some(expected), argument_error(TreetimeAncestralArgs::try_from(raw)));
  }

  #[test]
  fn test_timetree_gamma_categories_reach_the_sequence_inputs() -> Result<(), Report> {
    let raw = TreetimeTimetreeArgsRaw::try_parse_from([&TIMETREE[..], &["--gamma-categories", "4"]].concat())?;
    let actual = TreetimeTimetreeArgs::try_from(raw)?.sequences.site_model;
    assert_eq!(
      SiteModel {
        gamma_categories: NonZeroUsize::new(4).unwrap(),
        shared_params: ShareSpec::Default,
      },
      actual
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::gamma_categories(  &["--gamma-categories", "4"],     ("--gamma-categories", "gamma_categories"))]
  #[case::shared_params_none(&["--shared-params", "none"],     ("--shared-params",    "shared_params"))]
  #[case::shared_params(     &["--shared-params", "frequencies"], ("--shared-params", "shared_params"))]
  #[trace]
  fn test_timetree_marginal_site_model_with_input_branch_lengths_is_an_argument_error(
    #[case] args: &[&str],
    #[case] (flag, setting): (&str, &str),
  ) {
    let raw = TreetimeTimetreeArgsRaw::try_parse_from(
      [&TIMETREE[..], &["--branch-length-mode", "input"], args].concat(),
    )
    .unwrap();
    let expected = (
      format!("{flag} requires re-estimated branch lengths (--branch-length-mode marginal), but --branch-length-mode is input"),
      vec![setting.to_owned(), "branch_length_mode".to_owned()],
    );
    assert_eq!(Some(expected), argument_error(TreetimeTimetreeArgs::try_from(raw)));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::default(        &[],                                                          ShareSpec::Default)]
  #[case::none(           &["--shared-params", "none"],                                 ShareSpec::None)]
  #[case::parameter_list( &["--shared-params", "exchange-rates,frequencies"],           every_inferred(true, true))]
  #[case::map(            &["--shared-params", "{partitions: [a, b], params: [frequencies]}"], ShareSpec::Groups(vec![ShareGroupSpec { partitions: Some(vec!["a".to_owned(), "b".to_owned()]), params: SharedParams { frequencies: true, ..SharedParams::default() } }]))]
  #[trace]
  fn test_optimize_shared_params(#[case] args: &[&str], #[case] expected: ShareSpec) -> Result<(), Report> {
    let raw = TreetimeOptimizeArgsRaw::try_parse_from([&OPTIMIZE[..], args].concat())?;
    assert_eq!(expected, TreetimeOptimizeArgs::try_from(raw)?.sequences.site_model.shared_params);
    Ok(())
  }

  #[test]
  fn test_shared_params_none_with_a_group_is_an_argument_error() {
    let raw = TreetimeOptimizeArgsRaw::try_parse_from(
      [
        &OPTIMIZE[..],
        &["--shared-params", "none", "--shared-params", "frequencies"],
      ]
      .concat(),
    )
    .unwrap();
    let expected = (
      "--shared-params takes 'none' alone, but got 'none', 'frequencies'".to_owned(),
      vec!["shared_params".to_owned()],
    );
    assert_eq!(Some(expected), argument_error(TreetimeOptimizeArgs::try_from(raw)));
  }

  #[test]
  fn test_ancestral_shared_params_with_parsimony_is_an_argument_error() {
    let raw = TreetimeAncestralArgsRaw::try_parse_from(
      [
        &ANCESTRAL[..],
        &["--method-anc", "parsimony", "--shared-params", "none"],
      ]
      .concat(),
    )
    .unwrap();
    let expected = (
      "--shared-params applies only with --method-anc marginal: parsimony reconstruction uses no substitution model"
        .to_owned(),
      vec!["shared_params".to_owned(), "method_anc".to_owned()],
    );
    assert_eq!(Some(expected), argument_error(TreetimeAncestralArgs::try_from(raw)));
  }

  mod helpers {
    use treetime::gtr::shared_params::SharedParams;
    use treetime::partition::share::{ShareGroupSpec, ShareSpec};

    pub(super) fn every_inferred(exchange_rates: bool, frequencies: bool) -> ShareSpec {
      ShareSpec::Groups(vec![ShareGroupSpec {
        partitions: None,
        params: SharedParams {
          exchange_rates,
          frequencies,
          gamma_shape: false,
        },
      }])
    }
  }
}
