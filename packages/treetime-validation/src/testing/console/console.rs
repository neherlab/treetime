#![cfg_attr(
  dylint_lib = "custom",
  expect(debug_remnants, reason = "the validation report is printed to stdout")
)]

use crate::testing::framework::results::{TestFailure, TestResult, TestRunOutcome};
use crate::testing::framework::summary::TestSummary;
use crate::testing::framework::test_case::TestCase;
use eyre::Report;
use itertools::izip;
use std::fmt::Display;
use treetime_utils::fmt::float::float_to_significant_digits;
use treetime_utils::io::json::{JsonPretty, json_write_str};

const VERBOSE_LABEL_WIDTH: usize = 32;

pub(crate) struct ValidationConsole;

impl ValidationConsole {
  pub(crate) fn print_test_configuration<A: Display>(
    test_suite_name: &str,
    algorithms: &[A],
    total_available: usize,
    selected_count: usize,
    name_filter_applied: bool,
    slowness_threshold: f64,
    output_dir: &str,
  ) {
    println!("# {}\n", test_suite_name.to_uppercase());
    println!("## Configuration\n");
    println!("- Test suite: {test_suite_name}");
    println!(
      "- Algorithms: {}",
      algorithms.iter().map(|a| a.to_string()).collect::<Vec<_>>().join(", ")
    );
    println!("- Test cases: running {selected_count}/{total_available} test cases");
    if name_filter_applied {
      println!("  - --test-cases name filter applied");
    }
    if slowness_threshold < 1.0 {
      println!("  - --slowness threshold: {slowness_threshold}");
    }
    let skipped = total_available - selected_count;
    if skipped > 0 {
      println!("  - ⚠️ {skipped} test cases will be skipped");
    }
    println!("- Output directory: {output_dir}");
    println!();
  }

  pub(crate) fn print_test_case_list<T: TestCase>(cases: &[T], suite_name: &str) {
    println!("Available {suite_name} test cases:");
    for case in cases {
      println!(
        "  - {} (slowness: {}) : {}",
        case.name(),
        case.slowness(),
        case.description()
      );
    }
  }

  pub(crate) fn print_header(test_cases_count: usize, algorithms_count: usize) {
    let total_tests = test_cases_count * algorithms_count;
    println!("## Execution\n");
    println!("Running {test_cases_count} test cases with {algorithms_count} algorithms ({total_tests} total)\n");
  }

  pub(crate) fn print_progress_table_header() {
    println!(
      "| S  | {:^25} | {:^30} | {:^8} | {:^10} | {:^8} | {:^9} |",
      "Algorithm", "Test Case", "Time, ms", "R² err ppm", "RMSE", "Corr err"
    );
    println!(
      "|----|{:-<27}|{:-<32}|{:->10}|{:->12}|{:->10}|{:->11}|",
      "", "", "", "", "", ""
    );
  }

  pub(crate) fn print_success_row<T: TestCase>(result: &TestResult<T>) {
    let elapsed_ms = result.execution_time_ms;
    let r_squared = result.metrics.aggregate.domain_agreement.quality_metrics.r_squared;
    let r2_error_ppm = (1.0 - r_squared) * 1_000_000.0;
    let rmse = result.metrics.aggregate.domain_agreement.quality_metrics.rmse;
    let correlation = result.metrics.aggregate.domain_agreement.quality_metrics.correlation;
    let correlation_error_ppm = (1.0 - correlation) * 1_000_000.0;
    println!(
      "| ok | {:<25} | {:<30} | {:>8.1} | {:>10} | {:>8} | {:>9} |",
      result.algorithm,
      result.test_case.name(),
      elapsed_ms,
      float_to_significant_digits(r2_error_ppm, 3),
      float_to_significant_digits(rmse, 3),
      float_to_significant_digits(correlation_error_ppm, 3)
    );
  }

  pub(crate) fn print_failure_row<T: TestCase, A: Display>(test_case: &T, algorithm: A, elapsed_ms: f64) {
    println!(
      "| !! | {:<25} | {:<30} | {:>8.1} | {:>10} | {:>8} | {:>9} |",
      format!("{algorithm}"),
      test_case.name(),
      elapsed_ms,
      "FAILED",
      "FAILED",
      "FAILED"
    );
  }

  pub(crate) fn print_verbose_details<T: TestCase>(result: &TestResult<T>) {
    let m = &result.metrics;
    let tc = &result.test_case;
    let row = |label: &str, value: String| println!("      {label:<VERBOSE_LABEL_WIDTH$} {value}");
    let s6 = |value: f64| float_to_significant_digits(value, 6);
    let ppm = |value: f64| float_to_significant_digits((1.0 - value) * 1_000_000.0, 3);

    println!();
    println!("    --- Verbose Details: {} + {} ---", tc.name(), result.algorithm);

    println!("    Test Case Info:");
    row("Description:", tc.description().to_owned());
    row("Stress Type:", tc.stress_type().to_owned());
    row("Analytical Caution:", tc.analytical_caution().to_owned());
    let (domain_min, domain_max) = tc.input_grid_domain();
    row(
      "Grid Domain:",
      format!(
        "[{}, {}] ({} points)",
        float_to_significant_digits(domain_min, 4),
        float_to_significant_digits(domain_max, 4),
        tc.input_grid_n_points()
      ),
    );

    println!("    Quality Metrics:");
    let qm = &m.aggregate.domain_agreement.quality_metrics;
    row(
      "R-squared:",
      format!("{} (error: {} ppm)", s6(qm.r_squared), ppm(qm.r_squared)),
    );
    row(
      "Correlation:",
      format!("{} (error: {} ppm)", s6(qm.correlation), ppm(qm.correlation)),
    );
    row("RMSE:", s6(qm.rmse));
    row("Mass Error:", s6(qm.mass_error));
    row("Relative L2 Error:", s6(qm.rel_l2_error));

    println!("    Peak Metrics:");
    let pm = &m.aggregate.domain_agreement.peak_metrics;
    row("Location Error:", s6(pm.location_error));
    row("Value Error:", s6(pm.value_error));

    println!("    Error Statistics:");
    let abs = &m.aggregate.domain_agreement.abs_error_stats;
    let rel = &m.aggregate.domain_agreement.rel_error_stats;
    row(
      "Absolute Error:",
      format!("max={}, mean={}, std={}", s6(abs.max), s6(abs.mean), s6(abs.std)),
    );
    row(
      "Relative Error:",
      format!(
        "max={}, mean={}, mape={}%",
        s6(rel.max),
        s6(rel.mean),
        float_to_significant_digits(rel.mape, 3)
      ),
    );

    println!("    Pointwise Metrics:");
    let pw = &m.pointwise;
    row("Total Points:", format!("{} (dx={})", pw.total_points, s6(pw.dx)));
    let pws = &pw.errors.summary;
    row(
      "Pointwise Abs Error:",
      format!(
        "max={}, mean={}, std={}",
        s6(pws.abs_max),
        s6(pws.abs_mean),
        s6(pws.abs_std)
      ),
    );
    row(
      "Pointwise Rel Error:",
      format!(
        "max={}, mean={}, median={}",
        s6(pws.rel_max),
        s6(pws.rel_mean),
        s6(pws.rel_median)
      ),
    );
    row("Signed Bias:", s6(pws.signed_bias));
    row("Log Max Error:", s6(pws.log_max));

    println!("    Structural Metrics:");
    let st = &pw.structural.summary;
    row(
      "1st Derivative Error:",
      format!("max={}, mean={}", s6(st.d1_max), s6(st.d1_mean)),
    );
    row(
      "2nd Derivative Error:",
      format!("max={}, mean={}", s6(st.d2_max), s6(st.d2_mean)),
    );
    row("Symmetry Max:", s6(st.symmetry_max));
    row("Monotonicity Violations:", st.monotonicity_violation_count.to_string());

    println!("    Tolerance Compliance:");
    let tol = &pw.tolerance.summary;
    for (label, fraction) in izip!(["strict", "moderate", "loose"], tol.pass_fractions) {
      row(&format!("Pass rate ({label}):"), format!("{:.2}%", fraction * 100.0));
    }
    row("Support Mismatches:", tol.support_mismatch_count.to_string());

    println!("    Spatial Metrics:");
    let regions = &m.spatial.regional.summary;
    for (label, region) in [
      ("Peak Region Error:", &regions.peak_region),
      ("Tail Region Error:", &regions.tail_region),
    ] {
      row(
        label,
        format!("mean={}, max={}", s6(region.mean_error), s6(region.max_error)),
      );
    }
    let cum = &m.spatial.cumulative.summary;
    row(
      "Cumulative Error:",
      format!("final={}, max_abs={}", s6(cum.final_value), s6(cum.max_abs)),
    );
    let win = &m.spatial.windowed.summary;
    row(
      "Windowed Error:",
      format!(
        "rms_max={}, max_max={}",
        s6(win.sliding_rms_max),
        s6(win.sliding_max_max)
      ),
    );

    println!("    Performance:");
    row(
      "Execution Time:",
      format!("{}ms", float_to_significant_digits(result.execution_time_ms, 4)),
    );
    println!();
  }

  pub(crate) fn print_error_summary<T: TestCase>(failures: &[&TestFailure<T>]) -> Result<(), Report> {
    if failures.is_empty() {
      return Ok(());
    }

    println!("\n\n## Errors\n");
    for failure in failures {
      let test_case_json = json_write_str(&failure.test_case, JsonPretty(true))?;
      println!("❌ **ERROR**: {} + {}\n", failure.test_case.name(), failure.algorithm);
      println!("```");
      println!("{}", failure.error);
      println!("```\n");
      println!("**Test case:**");
      println!("```json\n{test_case_json}\n```\n");
    }
    Ok(())
  }

  pub(crate) fn print_summary<T: TestCase>(
    summary: &TestSummary,
    outcomes: &[TestRunOutcome<T>],
  ) -> Result<(), Report> {
    println!("\n## Results\n");

    Self::print_overall_statistics(summary);
    Self::print_per_test_case_comparison(outcomes);
    Self::print_unified_metrics_table(summary, outcomes)?;
    Ok(())
  }

  fn print_overall_statistics(summary: &TestSummary) {
    let total_tests = summary.total_tests;
    let total_successes = summary.total_successes;
    let total_failures = summary.total_failures;
    let total_algorithms = summary.total_algorithms;
    let execution_time_total_ms = summary.execution_time_total_ms;
    let test_suite = &summary.test_suite_name;

    println!("- Test suite: {test_suite}");
    println!("- Total tests run: {total_tests}");
    println!("- Successful runs: {total_successes}");
    println!("- Failed runs: {total_failures}");
    println!("- Total algorithms: {total_algorithms}");
    println!("- Total execution time: {execution_time_total_ms:.1}ms\n");
  }
}
