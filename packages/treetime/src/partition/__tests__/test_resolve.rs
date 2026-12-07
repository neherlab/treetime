#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::AlphabetName;
  use crate::gtr::gamma::NO_RATE_VARIATION;
  use crate::gtr::get_gtr::{F81Params, GtrModel, GtrModelName};
  use crate::partition::sites::SiteRange;
  use crate::test_utils::{SiteEntry, site_entry_plans};
  use eyre::Report;
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::str::FromStr;
  use treetime_utils::assert_error;

  #[test]
  fn test_resolve_rejects_an_alignment_without_sites() {
    assert_error!(
      site_entry_plans(&[], &[4, 0], &GtrModel::Infer, None, NO_RATE_VARIATION),
      "alignment 2 has no sites"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::k80_aa(    GtrModelName::K80,   AlphabetName::Aa,       "partition 1 has the model k80, which needs the alphabet nuc because it sets rates between nucleotides, but the alphabet is aa")]
  #[case::hky85_aa(  GtrModelName::HKY85, AlphabetName::Aa,       "partition 1 has the model hky85, which needs the alphabet nuc because it sets rates between nucleotides, but the alphabet is aa")]
  #[case::t92_aa(    GtrModelName::T92,   AlphabetName::AaNoStop, "partition 1 has the model t92, which needs the alphabet nuc because it sets rates between nucleotides, but the alphabet is aa-no-stop")]
  #[case::tn93_aa(   GtrModelName::TN93,  AlphabetName::Aa,       "partition 1 has the model tn93, which needs the alphabet nuc because it sets rates between nucleotides, but the alphabet is aa")]
  #[case::jtt92_aa(  GtrModelName::Jtt92, AlphabetName::Aa,       "partition 1 has the model jtt92, which needs the alphabet aa-no-stop because its matrix holds the 20 amino acids without the stop '*', but the alphabet is aa")]
  #[case::jtt92_nuc( GtrModelName::Jtt92, AlphabetName::Nuc,      "partition 1 has the model jtt92, which needs the alphabet aa-no-stop because its matrix holds the 20 amino acids without the stop '*', but the alphabet is nuc")]
  #[trace]
  fn test_resolve_rejects_a_run_model_without_its_alphabet(
    #[case] model: GtrModelName,
    #[case] alphabet: AlphabetName,
    #[case] expected: &str,
  ) {
    assert_error!(site_entry_plans(&[], &[30], &GtrModel::from(model), Some(alphabet), NO_RATE_VARIATION), expected);
  }

  #[test]
  fn test_resolve_names_the_rule_of_a_model_without_its_alphabet() -> Result<(), Report> {
    let entries = [
      SiteEntry::new(1, Some(vec![SiteRange::from_str("1-15")?]), GtrModel::Infer),
      SiteEntry::new(1, None, GtrModel::from(GtrModelName::HKY85)),
    ];
    assert_error!(
      site_entry_plans(
        &entries,
        &[30],
        &GtrModel::Infer,
        Some(AlphabetName::Aa),
        NO_RATE_VARIATION
      ),
      "alignment 1, partition rule 2: partition 2 has the model hky85, which needs the alphabet nuc because it sets \
       rates between nucleotides, but the alphabet is aa"
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::infer_aa(     GtrModelName::Infer, AlphabetName::Aa,       None    )]
  #[case::jc69_aa(      GtrModelName::JC69,  AlphabetName::Aa,       Some(21))]
  #[case::f81_aa(       GtrModelName::F81,   AlphabetName::Aa,       Some(21))]
  #[case::jc69_nuc(     GtrModelName::JC69,  AlphabetName::Nuc,      Some(4) )]
  #[case::hky85_nuc(    GtrModelName::HKY85, AlphabetName::Nuc,      Some(4) )]
  #[case::jtt92_no_stop(GtrModelName::Jtt92, AlphabetName::AaNoStop, Some(20))]
  #[trace]
  fn test_resolve_accepts_a_model_that_fits_the_alphabet(
    #[case] model: GtrModelName,
    #[case] alphabet: AlphabetName,
    #[case] n_states: Option<usize>,
  ) -> Result<(), Report> {
    let plans = site_entry_plans(&[], &[30], &GtrModel::from(model), Some(alphabet), NO_RATE_VARIATION)?;
    let built = plans
      .iter()
      .filter(|plan| !plan.model.is_infer())
      .map(|plan| Ok(plan.model.build(alphabet)?.pi().len()))
      .collect::<Result<Vec<_>, Report>>()?;
    assert_eq!(n_states.into_iter().collect::<Vec<_>>(), built);
    Ok(())
  }

  #[test]
  fn test_resolve_rejects_frequencies_of_another_alphabet() -> Result<(), Report> {
    let f81 = GtrModel::F81(F81Params {
      pi: Some(array![0.1, 0.2, 0.3, 0.4]),
      ..F81Params::default()
    });
    let entries = [
      SiteEntry::new(1, Some(vec![SiteRange::from_str("1-15")?]), f81),
      SiteEntry::new(1, None, GtrModel::Infer),
    ];
    assert_error!(
      site_entry_plans(
        &entries,
        &[30],
        &GtrModel::Infer,
        Some(AlphabetName::Aa),
        NO_RATE_VARIATION
      ),
      "alignment 1, partition rule 1: partition 1 has the model f81 with 4 values in pi, but the alphabet aa has 21 \
       states, so pi needs 21"
    );
    Ok(())
  }
}
