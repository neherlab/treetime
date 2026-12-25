use crate::interval::range::{from_interval_set, to_interval_set};
use gcollections::ops::Difference;

pub fn range_difference(x: &[(usize, usize)], y: &[(usize, usize)]) -> Vec<(usize, usize)> {
  let x = to_interval_set(x);
  let y = to_interval_set(y);
  let result = x.difference(&y);
  from_interval_set(result).collect()
}

#[cfg(test)]
mod tests {
  use super::*;
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::no_overlap(        (vec![(1, 6), (10, 16)], vec![(20, 26)]),                         vec![(1, 6), (10, 16)])]
  #[case::partial_overlap(   (vec![(1, 11)],          vec![(5, 16)]),                          vec![(1, 5)])]
  #[case::full_overlap(      (vec![(1, 6)],           vec![(1, 6)]),                           vec![])]
  #[case::multiple_overlaps( (vec![(1, 6), (6, 11)],  vec![(2, 8)]),                           vec![(1, 2), (8, 11)])]
  #[case::sub_intervals(     (vec![(1, 21)],          vec![(3, 6), (7, 10), (11, 14), (15, 18)]), vec![(1, 3), (6, 7), (10, 11), (14, 15), (18, 21)])]
  #[case::adjacent_intervals((vec![(1, 6), (6, 11)],  vec![(2, 7)]),                           vec![(1, 2), (7, 11)])]
  #[case::subtract_nothing(  (vec![(1, 5)],           vec![]),                                 vec![(1, 5)])]
  #[trace]
  fn test_range_difference(
    #[case] (x, y): (Vec<(usize, usize)>, Vec<(usize, usize)>),
    #[case] expected: Vec<(usize, usize)>,
  ) {
    assert_eq!(expected, range_difference(&x, &y));
  }
}
