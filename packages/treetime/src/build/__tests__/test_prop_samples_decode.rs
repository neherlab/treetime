#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::ancestral::mask::create_mask;
  use crate::build::samples::Samples;
  use crate::cancel::NoopCancel;
  use crate::partition::variable_sites::variable_site_columns;
  use crate::test_utils::{TestDataset, gen_alignment_with_indels};
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use proptest::prelude::{ProptestConfig, proptest};
  use proptest::test_runner::RngSeed;
  use rstest::rstest;
  use treetime_primitives::Seq;

  #[rstest]
  #[case::zika_20(TestDataset::Zika20)]
  #[case::ebola_20(TestDataset::Ebola20)]
  #[case::flu_20(TestDataset::Flu20)]
  #[case::rsv_a_20(TestDataset::RsvA20)]
  fn test_samples_decode_sequences_mask_and_variable_sites_of_dataset(
    #[case] dataset: TestDataset,
  ) -> Result<(), Report> {
    let seqs = dataset.alignment()?.into_iter().map(|record| record.seq).collect_vec();
    check(&seqs)
  }

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 200,
      rng_seed: RngSeed::Fixed(20_261_214),
      ..ProptestConfig::default()
    })]

    #[test]
    fn test_prop_samples_decode_sequences_mask_and_variable_sites(seqs in gen_alignment_with_indels()) {
      check(&seqs).unwrap();
    }
  }

  fn check(seqs: &[Seq]) -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let samples = Samples::encode(
      seqs
        .iter()
        .enumerate()
        .map(|(index, seq)| Ok((format!("s{index}"), seq))),
      &alphabet,
      &NoopCancel,
    )?;
    let length = samples.length();
    let decoded = (0..seqs.len())
      .map(|index| samples.sequence(index, &alphabet))
      .collect_vec();
    assert_eq!(seqs, decoded.as_slice());
    assert_eq!(create_mask(seqs, length, &alphabet), samples.mask());
    let tips = seqs.iter().collect_vec();
    let variable = samples
      .variable_columns(&alphabet)
      .into_iter()
      .positions(|variable| variable)
      .collect_vec();
    assert_eq!(variable_site_columns(length, &tips, &alphabet), variable);
    Ok(())
  }
}
