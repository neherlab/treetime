#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::query::Query;
  use crate::build::samples::Samples;
  use crate::cancel::NoopCancel;
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::atypical_records_first(helpers::Block::Atypical, helpers::Block::Common)]
  #[case::common_records_first(  helpers::Block::Common,   helpers::Block::Atypical)]
  #[trace]
  fn test_samples_encode_against_the_consensus_of_all_records(
    #[case] first: helpers::Block,
    #[case] second: helpers::Block,
  ) -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let seqs = first.rows().chain(second.rows()).collect_vec();

    let samples = Samples::encode(
      seqs.iter().enumerate().map(|(index, seq)| Ok((format!("s{index}"), seq))),
      &alphabet,
      &NoopCancel,
    )?;

    let majority_of_exact_states = helpers::s("AGCTAC");
    let expected = seqs
      .iter()
      .map(|seq| Query::from_seq(seq, &majority_of_exact_states, &alphabet))
      .collect_vec();
    let decoded = (0..seqs.len()).map(|index| samples.sequence(index, &alphabet)).collect_vec();
    assert_eq!(majority_of_exact_states, samples.reference);
    assert_eq!(expected, samples.queries);
    assert_eq!(seqs, decoded);
    Ok(())
  }

  mod helpers {
    use std::iter::repeat_n;
    use treetime_primitives::Seq;

    #[derive(Clone, Copy, Debug)]
    pub(super) enum Block {
      Atypical,
      Common,
    }

    impl Block {
      pub(super) fn rows(self) -> impl Iterator<Item = Seq> {
        match self {
          Self::Atypical => repeat_n(s("TRN-GY"), 150),
          Self::Common => repeat_n(s("AGCTAC"), 200),
        }
      }
    }

    pub(super) fn s(text: &str) -> Seq {
      Seq::try_from_str(text).expect("a valid sequence")
    }
  }
}
