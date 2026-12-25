use crate::testing::framework::results::TestResult;
use crate::testing::framework::summary::AlgorithmSummary;
use crate::testing::framework::test_case::TestCase;
use crate::testing::metrics::aggregate::domain_agreement::quality_metrics::QualityMetrics;
use crate::testing::metrics::spatial::regional::RegionalSummary;
use eyre::Report;
use ordered_float::OrderedFloat;
use treetime_utils::fmt::float::float_to_significant_digits;
use treetime_utils::iterator::mean_by_key::MeanByKey;

pub(crate) struct MetricCategory {
  pub(crate) name: &'static str,
  pub(crate) rows: Vec<(&'static str, String)>,
}

pub(crate) fn algorithm_metric_categories<T: TestCase>(
  summary: &AlgorithmSummary,
  results: &[&TestResult<T>],
) -> Result<Vec<MetricCategory>, Report> {
  let max = |key: fn(&TestResult<T>) -> f64| {
    sig(
      results
        .iter()
        .map(|r| key(r))
        .max_by_key(|v| OrderedFloat(*v))
        .unwrap_or(0.0),
    )
  };
  let mean = |key: fn(&TestResult<T>) -> f64| results.iter().mean_by_key(|r| key(r)).map(sig);
  let min_percent = |key: fn(&TestResult<T>) -> f64| {
    let min = results
      .iter()
      .map(|r| key(r) * 100.0)
      .min_by_key(|v| OrderedFloat(*v))
      .unwrap_or(0.0);
    format!("{min:.1}%")
  };
  let count_max = |key: fn(&TestResult<T>) -> usize| results.iter().map(|r| key(r)).max().unwrap_or(0).to_string();
  let ppm = |value: f64| sig((1.0 - value) * 1_000_000.0);

  Ok(vec![
    MetricCategory {
      name: "PERFORMANCE",
      rows: vec![
        ("Test count", summary.test_cases_count.to_string()),
        ("Execution time (ms)", sig(summary.execution_time_total_ms)),
        ("Success rate", format!("{:.1}%", summary.success_rate * 100.0)),
        ("Error count", summary.error_failures.to_string()),
      ],
    },
    MetricCategory {
      name: "QUALITY METRICS",
      rows: vec![
        ("R² error max (ppm)", ppm(summary.r2_min)),
        ("R² error min (ppm)", ppm(summary.r2_max)),
        ("R² error mean (ppm)", ppm(summary.r2_mean)),
        (
          "Correlation error (ppm)",
          ppm(results.iter().mean_by_key(|r| quality(r).correlation)?),
        ),
        ("RMSE (max)", max(|r| quality(r).rmse)),
        ("Mass conservation error (max)", max(|r| quality(r).mass_error.abs())),
        ("Relative L2 error (max)", max(|r| quality(r).rel_l2_error)),
      ],
    },
    MetricCategory {
      name: "AGGREGATE ERRORS",
      rows: vec![
        ("Absolute max", sig(summary.max_abs_error_overall)),
        (
          "Absolute mean",
          mean(|r| r.metrics.aggregate.domain_agreement.abs_error_stats.mean)?,
        ),
        ("Relative max", sig(summary.max_rel_error_overall)),
        (
          "Relative mean",
          mean(|r| r.metrics.aggregate.domain_agreement.rel_error_stats.mean)?,
        ),
      ],
    },
    MetricCategory {
      name: "POINTWISE ERRORS",
      rows: vec![
        ("Absolute max", max(|r| r.metrics.pointwise.errors.summary.abs_max)),
        ("Absolute mean", mean(|r| r.metrics.pointwise.errors.summary.abs_mean)?),
        ("Absolute std dev", max(|r| r.metrics.pointwise.errors.summary.abs_std)),
        ("Relative max", max(|r| r.metrics.pointwise.errors.summary.rel_max)),
        ("Relative mean", mean(|r| r.metrics.pointwise.errors.summary.rel_mean)?),
        (
          "Relative median",
          mean(|r| r.metrics.pointwise.errors.summary.rel_median)?,
        ),
        (
          "Signed bias (max)",
          max(|r| r.metrics.pointwise.errors.summary.signed_bias.abs()),
        ),
        ("Logarithmic max", max(|r| r.metrics.pointwise.errors.summary.log_max)),
      ],
    },
    MetricCategory {
      name: "STRUCTURAL",
      rows: vec![
        (
          "1st derivative error (max)",
          max(|r| r.metrics.pointwise.structural.summary.d1_max),
        ),
        (
          "1st derivative error (mean)",
          mean(|r| r.metrics.pointwise.structural.summary.d1_mean)?,
        ),
        (
          "2nd derivative error (max)",
          max(|r| r.metrics.pointwise.structural.summary.d2_max),
        ),
        (
          "2nd derivative error (mean)",
          mean(|r| r.metrics.pointwise.structural.summary.d2_mean)?,
        ),
        (
          "Symmetry residual (max)",
          max(|r| r.metrics.pointwise.structural.summary.symmetry_max),
        ),
        (
          "Monotonicity violations (max)",
          count_max(|r| r.metrics.pointwise.structural.summary.monotonicity_violation_count),
        ),
      ],
    },
    MetricCategory {
      name: "REGIONAL",
      rows: vec![
        (
          "Peak region error (mean)",
          mean(|r| regional(r).peak_region.mean_error)?,
        ),
        ("Peak region error (max)", max(|r| regional(r).peak_region.max_error)),
        (
          "Tail region error (mean)",
          mean(|r| regional(r).tail_region.mean_error)?,
        ),
        ("Tail region error (max)", max(|r| regional(r).tail_region.max_error)),
      ],
    },
    MetricCategory {
      name: "CUMULATIVE & WINDOWED",
      rows: vec![
        (
          "Cumulative error (final)",
          max(|r| r.metrics.spatial.cumulative.summary.final_value.abs()),
        ),
        (
          "Cumulative error (max abs)",
          max(|r| r.metrics.spatial.cumulative.summary.max_abs),
        ),
        (
          "Sliding RMS error (max)",
          max(|r| r.metrics.spatial.windowed.summary.sliding_rms_max),
        ),
        (
          "Sliding max error (max)",
          max(|r| r.metrics.spatial.windowed.summary.sliding_max_max),
        ),
      ],
    },
    MetricCategory {
      name: "TOLERANCE COMPLIANCE",
      rows: vec![
        ("Strict tolerance pass (min%)", min_percent(|r| pass_fractions(r)[0])),
        ("Moderate tolerance pass (min%)", min_percent(|r| pass_fractions(r)[1])),
        ("Loose tolerance pass (min%)", min_percent(|r| pass_fractions(r)[2])),
        (
          "Support mismatches (max)",
          count_max(|r| r.metrics.pointwise.tolerance.summary.support_mismatch_count),
        ),
      ],
    },
  ])
}

fn sig(value: f64) -> String {
  float_to_significant_digits(value, 3)
}

const fn quality<T: TestCase>(result: &TestResult<T>) -> &QualityMetrics {
  &result.metrics.aggregate.domain_agreement.quality_metrics
}

const fn regional<T: TestCase>(result: &TestResult<T>) -> &RegionalSummary {
  &result.metrics.spatial.regional.summary
}

const fn pass_fractions<T: TestCase>(result: &TestResult<T>) -> [f64; 3] {
  result.metrics.pointwise.tolerance.summary.pass_fractions
}
