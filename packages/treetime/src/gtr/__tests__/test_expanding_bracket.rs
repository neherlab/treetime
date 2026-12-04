#[cfg(test)]
mod tests {
  use crate::gtr::expanding_bracket::{
    Minimum, MinimumAt, RangeEnd, SearchRange, minimize_with_expanding_bracket,
  };
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::falls_toward_the_lower_end(1.0,  0.0,  RangeEnd::Lower)]
  #[case::falls_toward_the_upper_end(-1.0, 0.0,  RangeEnd::Upper)]
  #[case::starts_at_the_lower_end(   1.0,  -5.0, RangeEnd::Lower)]
  #[case::starts_at_the_upper_end(   -1.0, 5.0,  RangeEnd::Upper)]
  #[trace]
  fn test_expanding_bracket_takes_the_end_toward_which_a_monotone_objective_falls(
    #[case] slope: f64,
    #[case] start: f64,
    #[case] end: RangeEnd,
  ) -> Result<(), Report> {
    let range = SearchRange {
      lower: -5.0,
      upper: 5.0,
      step: 0.1,
      abs_tol: 1e-4,
    };
    let expected = (range.end(end), MinimumAt::End(end));

    let Minimum { x, at, .. } = minimize_with_expanding_bracket(&range, start, |x| Ok(slope * x))?;

    assert_eq!(expected, (x, at));
    Ok(())
  }
}
