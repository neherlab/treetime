#[cfg(test)]
mod tests {
  use crate::gtr::expanding_bracket::{Minimum, MinimumAt, minimize_with_expanding_bracket};
  use eyre::Report;
  use helpers::{asymmetric_valley, evaluations_to_close_and_shrink_the_bracket, rate_range};
  use proptest::prelude::*;
  use std::cell::Cell;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::prop_assert_abs_diff_eq;

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]

    #[test]
    fn test_prop_expanding_bracket_finds_the_interior_minimum_in_evaluations_that_grow_with_the_distance(
      minimum in (rate_range().lower + 1.0)..(rate_range().upper - 1.0),
      start in (rate_range().lower + 1.0)..(rate_range().upper - 1.0),
    ) {
      let calls = Cell::new(0_usize);
      let found = minimize_with_expanding_bracket(&rate_range(), start, None, |x| {
        calls.set(calls.get() + 1);
        Ok::<f64, Report>(asymmetric_valley(minimum, x))
      });
      let Ok(Minimum { x, at, .. }) = found else {
        return Err(TestCaseError::fail(format!("the search failed: {found:?}")));
      };

      prop_assert_eq!(MinimumAt::Interior, at);
      prop_assert_abs_diff_eq!(minimum, x, epsilon = 1e-4);
      let bound = evaluations_to_close_and_shrink_the_bracket(start, minimum);
      prop_assert!(
        calls.get().to_f64_exact() <= bound,
        "{} evaluations from {start} to the minimum at {minimum}, more than {bound}: the start, the two first steps, \
         the golden-ratio steps up to one step past the minimum, and twice the golden-section steps that shrink the \
         last bracket to the tolerance",
        calls.get()
      );
    }
  }

  mod helpers {
    use crate::gtr::expanding_bracket::SearchRange;
    use std::f64::consts::GOLDEN_RATIO;

    const STEP: f64 = 0.1;

    const TOL: f64 = 1e-4;

    pub(super) fn rate_range() -> SearchRange {
      let half_width = 1e20_f64.ln();
      SearchRange {
        lower: -half_width,
        upper: half_width,
        step: STEP,
        abs_tol: TOL,
      }
    }

    pub(super) fn asymmetric_valley(minimum: f64, x: f64) -> f64 {
      let offset = x - minimum;
      offset.exp() - offset
    }

    pub(super) fn evaluations_to_close_and_shrink_the_bracket(start: f64, minimum: f64) -> f64 {
      let distance = (minimum - start).abs();
      let steps_to_pass = ((distance * (GOLDEN_RATIO - 1.0) / STEP).ln_1p() / GOLDEN_RATIO.ln()).floor() + 1.0;
      let expansion = 3.0 + steps_to_pass + 1.0;
      let last_bracket = STEP * GOLDEN_RATIO.powf(steps_to_pass) * (1.0 + GOLDEN_RATIO);
      let golden_steps = ((last_bracket / (4.0 * TOL)).ln() / GOLDEN_RATIO.ln()).ceil();
      expansion + 2.0 * golden_steps
    }
  }
}
