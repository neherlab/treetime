#[cfg(test)]
mod tests {
  use crate::coalescent::__tests__::helpers::tests::{band, expectation, setup_graph};
  use crate::coalescent::skyline::{SkylineParams, optimize_skyline};
  use crate::progress::NoopProgress;
  use proptest::prelude::*;

  use treetime_utils::{prop_assert_array_finite, prop_assert_array_nonneg};

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn test_prop_skyline_confidence_band_brackets_estimate(
      n_points in 1_usize..12,
      stiffness in 0.01_f64..10.0,
      n_std in 0.0_f64..4.0,
    ) {
      let (graph, constraints) = setup_graph().unwrap();
      let params = SkylineParams {
        n_points,
        stiffness,
        n_std,
        ..SkylineParams::default()
      };

      let result = optimize_skyline(&params, &expectation(&graph, &constraints), &NoopProgress).unwrap();

      let band = band(&result);
      prop_assert_array_finite!(band.lower);
      prop_assert_array_finite!(band.upper);
      prop_assert_array_nonneg!(result.tc_schedule.values() - &band.lower, epsilon = 1e-14);
      prop_assert_array_nonneg!(&band.upper - result.tc_schedule.values(), epsilon = 1e-14);
    }
  }
}
