#[cfg(test)]
mod tests {
  use crate::build::library_params::cmaple::CmapleArgs;
  use crate::build::library_params::fasttree::{FasttreeArgs, FasttreeCat, FasttreeModel, FasttreeRates};
  use crate::build::library_params::input::LibraryInput;
  use crate::build::library_params::iqtree::{IqtreeArgs, IqtreeModel, IqtreePreset, IqtreeStop};
  use crate::build::library_params::model::{DnaSubstitution, RateCategories, SiteRates};
  use crate::build::resolve::resolve_params;
  use crate::{o, vec_of_owned};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::error::report_to_string;
  use treetime_utils::io::json::json_read_str;

  #[rstest]
  #[case::fast_is_the_augur_default(
    IqtreeArgs::default(),
    ("GTR", vec_of_owned!["-ninit", "2", "-n", "2", "--epsilon", "0.05"])
  )]
  #[case::thorough_is_the_ncov_setting(
    IqtreeArgs { preset: Some(IqtreePreset::Thorough), ..IqtreeArgs::default() },
    ("GTR", vec_of_owned!["-ninit", "10", "-n", "4", "--epsilon", "0.05"])
  )]
  #[case::full_with_model_and_polytomies(
    IqtreeArgs {
      preset: Some(IqtreePreset::Full),
      model: Some(IqtreeModel {
        substitution: DnaSubstitution::Tim2e,
        empirical_frequencies: true,
        invariable_sites: true,
        rates: SiteRates::FreeRate(RateCategories { categories: 5 }),
      }),
      polytomies: Some(true),
      ..IqtreeArgs::default()
    },
    ("TIM2e+F+I+R5", vec_of_owned!["-ninit", "100", "--epsilon", "0.01", "--polytomy"])
  )]
  #[case::gamma_rates(
    IqtreeArgs {
      model: Some(IqtreeModel { rates: SiteRates::Gamma(RateCategories::default()), ..IqtreeModel::default() }),
      ..IqtreeArgs::default()
    },
    ("GTR+G4", vec_of_owned!["-ninit", "2", "-n", "2", "--epsilon", "0.05"])
  )]
  #[trace]
  fn test_iqtree_library_input(#[case] args: IqtreeArgs, #[case] (model, options): (&str, Vec<String>)) {
    let params = resolve_params(&args).params;
    let expected = LibraryInput {
      model: o!(model),
      options,
      outgroup: None,
    };
    assert_eq!(expected, params.library_input());
  }

  #[rstest]
  #[case::default_is_jukes_cantor_with_20_cat_categories(
    FasttreeArgs::default(),
    vec_of_owned!["-nt", "-nosupport", "-cat", "20"]
  )]
  #[case::gtr_with_gamma(
    FasttreeArgs {
      model: Some(FasttreeModel::Gtr),
      rates: Some(FasttreeRates::Cat(FasttreeCat { categories: 8, gamma: true })),
      ..FasttreeArgs::default()
    },
    vec_of_owned!["-nt", "-nosupport", "-gtr", "-cat", "8", "-gamma"]
  )]
  #[case::one_rate(
    FasttreeArgs { rates: Some(FasttreeRates::None), ..FasttreeArgs::default() },
    vec_of_owned!["-nt", "-nosupport", "-nocat"]
  )]
  #[trace]
  fn test_fasttree_library_input(#[case] args: FasttreeArgs, #[case] options: Vec<String>) {
    let params = resolve_params(&args).params;
    let expected = LibraryInput {
      model: o!(""),
      options,
      outgroup: None,
    };
    assert_eq!(expected, params.library_input());
  }

  #[test]
  fn test_cmaple_library_input_default_is_gtr() {
    let params = resolve_params(&CmapleArgs::default()).params;
    let expected = LibraryInput {
      model: o!("GTR"),
      options: vec![],
      outgroup: None,
    };
    assert_eq!(expected, params.library_input());
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::unit_variant(            r#"{"kind": "no-improvement"}"#,                     Ok(IqtreeStop::NoImprovement))]
  #[case::struct_variant(          r#"{"kind": "fixed", "iterations": 2}"#,             Ok(IqtreeStop::Fixed { iterations: 2 }))]
  #[case::unit_variant_typo(       r#"{"kind": "no-improvement", "typo": 1}"#,          Err("When parsing JSON: Unexpected: unknown field `typo`, there are no fields at line 1 column 28 (path: typo)"))]
  #[case::struct_variant_typo(     r#"{"kind": "fixed", "iterations": 2, "typo": 1}"#,  Err("When parsing JSON: Unexpected: unknown field `typo`, expected `iterations` at line 1 column 36 (path: typo)"))]
  #[trace]
  fn test_iqtree_stop_reads_only_the_fields_of_its_variant(#[case] text: &str, #[case] expected: Result<IqtreeStop, &str>) {
    let actual = json_read_str::<IqtreeStop>(text).map_err(|report| report_to_string(&report));
    assert_eq!(expected.map_err(str::to_owned), actual);
  }
}
