#[cfg(test)]
mod tests {
  use crate::coalescent::__tests__::helpers::tests::{constant_skyline, expectation, graph_with_dates};
  use crate::coalescent::mean_field::TimeSpan;
  use crate::coalescent::skyline::{SkylineParams, UnfinishedCause, optimize_skyline, solve_log_tc};
  use crate::progress::NoopProgress;
  use crate::{pretty_assert_abs_diff_eq, pretty_assert_ulps_eq};
  use eyre::Report;
  use maplit::btreemap;
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use treetime_grid::piecewise_constant_fn::PiecewiseConstantFn;
  use treetime_io::dates_csv::DateConstraint;
  use treetime_utils::assert_error;
  use treetime_utils::pretty_assert_relative_eq;

  const SMALL_TREE_NWK: &str = "((leaf1:1.0,leaf2:1.0)internal1:1.0,leaf3:1.0)root:1.0;";

  fn star_tree_dates() -> BTreeMap<String, Option<DateConstraint>> {
    btreemap! {
      "root".to_owned() => Some(DateConstraint::exact(2000.0)),
      "a".to_owned() => Some(DateConstraint::exact(2010.0)),
      "b".to_owned() => Some(DateConstraint::exact(2010.0)),
      "c".to_owned() => Some(DateConstraint::exact(2010.0)),
      "d".to_owned() => Some(DateConstraint::exact(2010.0)),
    }
  }

  fn small_tree_dates() -> BTreeMap<String, Option<DateConstraint>> {
    scaled_small_tree_dates(1.0)
  }

  fn scaled_small_tree_dates(s: f64) -> BTreeMap<String, Option<DateConstraint>> {
    let base = 2000.0;
    btreemap! {
      "root".to_owned() => Some(DateConstraint::exact(base)),
      "internal1".to_owned() => Some(DateConstraint::exact(base + s * 5.0)),
      "leaf1".to_owned() => Some(DateConstraint::exact(base + s * 10.0)),
      "leaf2".to_owned() => Some(DateConstraint::exact(base + s * 10.0)),
      "leaf3".to_owned() => Some(DateConstraint::exact(base + s * 12.0)),
    }
  }

  #[test]
  fn test_optimize_skyline_returns_result() -> Result<(), Report> {
    let (graph, constraints) = graph_with_dates(SMALL_TREE_NWK, &small_tree_dates())?;
    let params = SkylineParams {
      n_points: 5,
      ..SkylineParams::default()
    };

    let result = optimize_skyline(&params, &expectation(&graph, &constraints), &NoopProgress)?;

    assert_eq!(6, result.segment_boundaries.len());
    assert_eq!(5, result.tc_schedule.values().len());
    pretty_assert_ulps_eq!(
      result.tc_schedule.breakpoints().view(),
      result.segment_boundaries.slice(ndarray::s![1..5]),
      max_ulps = 4
    );
    assert!(result.fit.log_likelihood.value().is_finite());

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::negative(         -1.0,          "Skyline confidence must be finite and nonnegative, got -1")]
  #[case::not_a_number(     f64::NAN,      "Skyline confidence must be finite and nonnegative, got NaN")]
  #[case::positive_infinity(f64::INFINITY, "Skyline confidence must be finite and nonnegative, got inf")]
  #[trace]
  fn test_optimize_skyline_rejects_invalid_confidence(
    #[case] n_std: f64,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let (graph, constraints) = graph_with_dates(SMALL_TREE_NWK, &small_tree_dates())?;
    let params = SkylineParams {
      n_std,
      ..SkylineParams::default()
    };

    assert_error!(optimize_skyline(&params, &expectation(&graph, &constraints), &NoopProgress), expected);
    Ok(())
  }

  #[test]
  fn test_optimize_skyline_tc_values_positive() -> Result<(), Report> {
    let (graph, constraints) = graph_with_dates(SMALL_TREE_NWK, &small_tree_dates())?;
    let params = SkylineParams {
      n_points: 5,
      ..SkylineParams::default()
    };

    let result = optimize_skyline(&params, &expectation(&graph, &constraints), &NoopProgress)?;

    for &tc in result.tc_schedule.values() {
      assert!(
        tc > 0.0 && tc.is_finite(),
        "Tc segment value must be positive and finite, got {tc}"
      );
    }

    Ok(())
  }

  #[test]
  fn test_optimize_skyline_larger_tree() -> Result<(), Report> {
    const TREE_NWK: &str = "(((a:1,b:1)ab:1,(c:1,d:1)cd:1)abcd:1,((e:1,f:1)ef:1,(g:1,h:1)gh:1)efgh:1)root:1;";
    let dates = btreemap! {
      "root".to_owned() => Some(DateConstraint::exact(2000.0)),
      "abcd".to_owned() => Some(DateConstraint::exact(2002.0)),
      "efgh".to_owned() => Some(DateConstraint::exact(2002.0)),
      "ab".to_owned() => Some(DateConstraint::exact(2004.0)),
      "cd".to_owned() => Some(DateConstraint::exact(2004.0)),
      "ef".to_owned() => Some(DateConstraint::exact(2004.0)),
      "gh".to_owned() => Some(DateConstraint::exact(2004.0)),
      "a".to_owned() => Some(DateConstraint::exact(2006.0)),
      "b".to_owned() => Some(DateConstraint::exact(2007.0)),
      "c".to_owned() => Some(DateConstraint::exact(2008.0)),
      "d".to_owned() => Some(DateConstraint::exact(2009.0)),
      "e".to_owned() => Some(DateConstraint::exact(2010.0)),
      "f".to_owned() => Some(DateConstraint::exact(2011.0)),
      "g".to_owned() => Some(DateConstraint::exact(2012.0)),
      "h".to_owned() => Some(DateConstraint::exact(2013.0)),
    };

    let (graph, constraints) = graph_with_dates(TREE_NWK, &dates)?;
    let params = SkylineParams {
      n_points: 10,
      ..SkylineParams::default()
    };

    let result = optimize_skyline(&params, &expectation(&graph, &constraints), &NoopProgress)?;

    assert_eq!(10, result.tc_schedule.values().len());
    assert!(result.fit.log_likelihood.value().is_finite());

    Ok(())
  }

  #[test]
  fn test_skyline_constant_tc_of_a_star_tree_is_the_kingman_estimate() -> Result<(), Report> {
    let (graph, constraints) = graph_with_dates("(a:1,b:1,c:1,d:1)root:1;", &star_tree_dates())?;

    let result = constant_skyline(&expectation(&graph, &constraints))?;

    pretty_assert_relative_eq!(20.0, result.tc_schedule.values()[0], max_relative = 1e-15);
    pretty_assert_relative_eq!(
      -3.0 - 3.0 * 20.0_f64.ln(),
      result.fit.log_likelihood.value(),
      max_relative = 1e-15
    );
    Ok(())
  }

  #[test]
  fn test_skyline_merger_rate_and_span_of_a_star_tree_follow_the_lineage_count() -> Result<(), Report> {
    let (graph, constraints) = graph_with_dates("(a:1,b:1,c:1,d:1)root:1;", &star_tree_dates())?;
    let expectation = expectation(&graph, &constraints);
    let tc = 2.0;

    let rate = expectation.merger_rate_schedule(&PiecewiseConstantFn::new(array![], array![tc]))?;

    assert_eq!(
      TimeSpan {
        t_min: 2000.0,
        t_max: 2010.0
      },
      expectation.span()
    );
    pretty_assert_ulps_eq!(3.0 / (2.0 * tc), rate.eval(2005.0), max_ulps = 4);
    pretty_assert_ulps_eq!(0.5 / (2.0 * tc), rate.eval(1990.0), max_ulps = 4);
    Ok(())
  }

  #[test]
  fn test_skyline_beats_or_matches_constant_tc() -> Result<(), Report> {
    let (graph, constraints) = graph_with_dates(SMALL_TREE_NWK, &small_tree_dates())?;
    let node_times = expectation(&graph, &constraints);
    let params = SkylineParams {
      n_points: 4,
      stiffness: 1e-6,
      tolerance: 1e-12,
      ..SkylineParams::default()
    };

    let result = optimize_skyline(&params, &node_times, &NoopProgress)?;

    let constant_tc = constant_skyline(&node_times)?;
    assert!(
      result.fit.log_likelihood.value() >= constant_tc.fit.log_likelihood.value() - 1e-10,
      "skyline LL {} should be >= constant-Tc LL {}",
      result.fit.log_likelihood.value(),
      constant_tc.fit.log_likelihood.value()
    );

    Ok(())
  }

  #[test]
  fn test_skyline_scale_invariant_trajectory() -> Result<(), Report> {
    let params = SkylineParams {
      n_points: 4,
      stiffness: 2.0,
      n_std: 2.0,
      tolerance: 1e-12,
      max_iter: 1000,
    };
    let s = 3.0;

    let (g1, c1) = graph_with_dates(SMALL_TREE_NWK, &scaled_small_tree_dates(1.0))?;
    let (gs, cs) = graph_with_dates(SMALL_TREE_NWK, &scaled_small_tree_dates(s))?;
    let r1 = optimize_skyline(&params, &expectation(&g1, &c1), &NoopProgress)?;
    let rs = optimize_skyline(&params, &expectation(&gs, &cs), &NoopProgress)?;

    for i in 0..params.n_points {
      let expected = s * r1.tc_schedule.values()[i];
      let rel = ((rs.tc_schedule.values()[i] - expected) / expected).abs();
      assert!(
        rel < 1e-10,
        "segment {i}: scaled Tc {} should be s×{} = {expected} (rel err {rel:.2e})",
        rs.tc_schedule.values()[i],
        r1.tc_schedule.values()[i]
      );
    }

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::optimal_start_without_iterations(  ((&[2.0, 4.0][..], &[1.0, 2.0][..]), (2.0, 0)),   None)]
  #[case::iteration_limit_before_the_optimum(((&[2.0, 8.0][..], &[1.0, 1.0][..]), (2.0, 0)),   Some(UnfinishedCause::IterationLimit))]
  #[case::converges_within_the_limit(        ((&[2.0, 8.0][..], &[1.0, 1.0][..]), (2.0, 100)), None)]
  #[case::last_step_below_the_cost_rounding(
    ((&[2.400000000000091, 2.3999999999998636, 6.800000000000182, 7.199999999999591, 1.2000000000002728][..], &[1.0, 0.0, 1.0, 0.0, 0.0][..]), (9.438608066348298, 100)),
    None,
  )]
  #[trace]
  fn test_solve_log_tc_checks_convergence_at_the_last_estimate(
    #[case] ((i_seg, m_seg), (stiffness, max_iter)): ((&[f64], &[f64]), (f64, u64)),
    #[case] expected: Option<UnfinishedCause>,
  ) -> Result<(), Report> {
    let solution = solve_log_tc(i_seg, m_seg, stiffness, 1e-8, max_iter)?;
    assert_eq!(expected, solution.unfinished);
    Ok(())
  }

  #[test]
  fn test_solve_log_tc_moves_an_empty_segment_to_the_mean_of_its_neighbours_under_weak_smoothing() -> Result<(), Report>
  {
    let solution = solve_log_tc(&[2.0, 0.0, 8.0], &[1.0, 0.0, 1.0], 1e-9, 1e-8, 100)?;
    assert_eq!(None, solution.unfinished);
    pretty_assert_abs_diff_eq!(4.0_f64.ln(), solution.z[1], epsilon = 1e-6);
    Ok(())
  }
}
