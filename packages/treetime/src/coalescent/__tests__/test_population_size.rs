#[cfg(test)]
mod tests {
  use crate::coalescent::population_size::effective_population_size;
  use crate::pretty_assert_ulps_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::default_factor(   2.0, 50.0, 100.0)]
  #[case::fractional_factor(4.0,  0.25,  1.0)]
  #[trace]
  fn test_population_size_value_equals_tc_times_factor(
    #[case] tc: f64,
    #[case] gen_per_year: f64,
    #[case] expected: f64,
  ) {
    pretty_assert_ulps_eq!(expected, effective_population_size(tc, gen_per_year), max_ulps = 4);
  }
}
