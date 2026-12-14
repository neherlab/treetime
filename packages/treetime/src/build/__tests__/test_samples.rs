#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::pipeline::{SampleOrder, sample_order};
  use crate::build::samples::{SEED_POOL, Samples};
  use crate::cancel::NoopCancel;
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use treetime_primitives::{AsciiChar, Seq, StateSet};

  fn s(text: &str) -> Seq {
    Seq::try_from_str(text).expect("a valid sequence")
  }

  fn encode(seqs: &[Seq]) -> Result<Samples, Report> {
    Samples::encode(
      seqs
        .iter()
        .enumerate()
        .map(|(index, seq)| Ok((format!("s{index}"), seq))),
      &Alphabet::default(),
      &NoopCancel,
    )
  }

  /// Every record of the seed pool is missing at site 2, and the first later chunk observes it
  fn late_observation(late: &[Seq]) -> Vec<Seq> {
    let mut seqs = vec![s("ACNTA"); SEED_POOL];
    seqs.extend_from_slice(late);
    seqs
  }

  #[test]
  fn test_samples_reference_is_the_majority_of_the_seeds() -> Result<(), Report> {
    let samples = encode(&[s("AAAA"), s("ACAA"), s("ACGA"), s("TTTT"), s("NNNN")])?;
    assert_eq!(vec![0, 1, 2], samples.seeds);
    assert_eq!(s("ACAA"), samples.reference);
    Ok(())
  }

  #[test]
  fn test_samples_seeds_are_the_most_complete_records() -> Result<(), Report> {
    let samples = encode(&[s("ANNA"), s("ACGA"), s("NCGN"), s("ACGT"), s("A-GA")])?;
    assert_eq!(vec![1, 3, 4], samples.seeds);
    Ok(())
  }

  #[test]
  fn test_samples_backfill_from_a_later_chunk() -> Result<(), Report> {
    let samples = encode(&late_observation(&[s("ACGTA"), s("ACTTA"), s("ACTTA")]))?;
    assert_eq!(s("ACTTA"), samples.reference);
    let entries = |index: usize| samples.queries[index].entries().to_vec();
    assert_eq!(
      vec![(2, StateSet::from_char(AsciiChar::from_byte_unchecked(b'G')))],
      entries(SEED_POOL)
    );
    assert_eq!(Vec::<(usize, StateSet)>::new(), entries(SEED_POOL + 1));
    for index in 0..SEED_POOL {
      assert_eq!(Vec::<(usize, StateSet)>::new(), entries(index), "query {index}");
    }
    Ok(())
  }

  #[test]
  fn test_samples_backfill_matches_seeds_that_observe_the_site() -> Result<(), Report> {
    let late = [s("ACTTA"), s("ACTTA"), s("ACGTA")];
    let backfilled = encode(&late_observation(&late))?;
    let mut observed = late_observation(&late);
    observed[0] = s("ACTTA");
    let seeded = encode(&observed)?;
    assert_eq!(seeded.reference, backfilled.reference);
    assert_eq!(
      seeded.queries[SEED_POOL..].to_vec(),
      backfilled.queries[SEED_POOL..].to_vec()
    );
    Ok(())
  }

  #[test]
  fn test_samples_backfill_from_an_ambiguous_state() -> Result<(), Report> {
    let samples = encode(&late_observation(&[s("ACKTA")]))?;
    assert!(
      Alphabet::default()
        .canonical_states(AsciiChar::from_byte_unchecked(b'K'))?
        .contains(samples.reference[2]),
      "reference state {} at the site only K observes",
      samples.reference[2]
    );
    assert_eq!(
      Vec::<usize>::new(),
      samples.queries[SEED_POOL]
        .entries()
        .iter()
        .map(|&(pos, _)| pos)
        .filter(|&pos| pos != 2)
        .collect::<Vec<_>>()
    );
    Ok(())
  }

  #[test]
  fn test_samples_seeds_are_placed_first() -> Result<(), Report> {
    let samples = encode(&[s("ANNA"), s("ACGA"), s("NCGN"), s("ACGT"), s("A-GA")])?;
    let order = sample_order(&samples.queries, SampleOrder::Input, &samples.seeds);
    assert_eq!(vec![1, 3, 4, 0, 2], order);
    let order = sample_order(&samples.queries, SampleOrder::FewestMissingFirst, &samples.seeds);
    assert_eq!(vec![1, 3, 4, 0, 2], order);
    Ok(())
  }

  #[test]
  fn test_samples_unobserved_site_is_missing_everywhere() -> Result<(), Report> {
    let samples = encode(&late_observation(&[s("ACNTA")]))?;
    for query in &samples.queries {
      assert!(query.states(2, &samples.reference).is_none());
    }
    Ok(())
  }
}
