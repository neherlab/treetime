#[cfg(test)]
mod tests {
  use crate::interval::range::{range_contains, range_position};
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  const RANGES: &[(usize, usize)] = &[(2, 5), (5, 7), (10, 11), (20, 30)];

  #[test]
  fn test_range_contains_matches_a_scan_of_sorted_disjoint_ranges() {
    let expected = (0..35)
      .filter(|&pos| RANGES.iter().any(|&(start, end)| start <= pos && pos < end))
      .collect::<Vec<_>>();
    let actual = (0..35).filter(|&pos| range_contains(RANGES, pos)).collect::<Vec<_>>();
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_range_position_finds_the_entry_that_holds_a_position() {
    let expected = (0..35)
      .map(|pos| RANGES.iter().position(|&(start, end)| start <= pos && pos < end))
      .collect::<Vec<_>>();
    let actual = (0..35)
      .map(|pos| range_position(RANGES, pos, |&range| range))
      .collect::<Vec<_>>();
    assert_eq!(expected, actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::no_ranges(       &[],        0,  false)]
  #[case::start_inclusive( &[(3, 6)],  3,  true)]
  #[case::end_exclusive(   &[(3, 6)],  6,  false)]
  #[case::before(          &[(3, 6)],  2,  false)]
  #[case::from_zero(       &[(0, 1)],  0,  true)]
  #[trace]
  fn test_range_contains_bounds(#[case] ranges: &[(usize, usize)], #[case] pos: usize, #[case] expected: bool) {
    assert_eq!(expected, range_contains(ranges, pos));
  }
}
