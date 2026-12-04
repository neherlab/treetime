#[cfg(test)]
mod tests {
  use crate::nwk::{NwkParse, NwkWriteOptions, nwk_read, nwk_write_str};
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_graph::keymap;
  use treetime_graph::schedule::GraphSchedule;

  #[rustfmt::skip]
  #[rstest]
  #[case::full_precision(None,    "(A:0.00123456789,B:0.2)root;")]
  #[case::six_digits(    Some(6), "(A:0.00123457,B:0.2)root;"   )]
  #[trace]
  fn test_nwk_write_branch_lengths_with_significant_digits(
    #[case] digits: Option<u8>,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let NwkParse {
      graph,
      names,
      branch_lengths,
      ..
    } = nwk_read(b"(A:0.00123456789,B:0.2)root;".as_slice())?;
    let options = NwkWriteOptions {
      weight_significant_digits: digits,
      ..NwkWriteOptions::default()
    };

    let actual = nwk_write_str(
      &GraphSchedule::new(&graph)?.into_tree()?,
      &names,
      &branch_lengths,
      &options,
      &keymap! {},
    )?;

    assert_eq!(expected, actual);
    Ok(())
  }
}
