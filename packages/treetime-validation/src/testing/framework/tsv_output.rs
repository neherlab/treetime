use crate::testing::framework::results::{TestResult, TestRunOutcome};
use crate::testing::framework::test_case::TestCase;
use crate::testing::metrics::config::is_negligible;
use eyre::{Report, WrapErr};
use itertools::{Itertools, chain, izip};
use std::collections::BTreeMap;
use std::fs;
use treetime_io::csv::{CsvWriter, TableFormat};
use treetime_utils::make_error;

pub(crate) fn generate_tsv_outputs<T>(output_dir: &str, outcomes: &[TestRunOutcome<T>]) -> Result<(), Report>
where
  T: TestCase,
{
  for result in outcomes.iter().filter_map(TestRunOutcome::success) {
    let algorithm_dir = format!("{output_dir}/{}/{}", result.test_case.name(), result.algorithm);
    fs::create_dir_all(&algorithm_dir).wrap_err_with(|| format!("When creating directory '{algorithm_dir}'"))?;
    write_reference_functions_tsv(result, &algorithm_dir)?;
    write_convolution_results_tsv(result, &algorithm_dir)?;
  }

  write_comparative_summary_tsv(output_dir, outcomes)?;

  Ok(())
}

fn write_reference_functions_tsv<T>(result: &TestResult<T>, output_dir: &str) -> Result<(), Report>
where
  T: TestCase,
{
  let tsv_path = format!("{output_dir}/reference_functions.tsv");

  if result.f_x_values.len() != result.f_y_values.len() {
    return make_error!(
      "f_x_values length ({}) != f_y_values length ({})",
      result.f_x_values.len(),
      result.f_y_values.len()
    );
  }

  if result.g_x_values.len() != result.g_y_values.len() {
    return make_error!(
      "g_x_values length ({}) != g_y_values length ({})",
      result.g_x_values.len(),
      result.g_y_values.len()
    );
  }

  let mut writer = CsvWriter::create(&tsv_path, TableFormat::Tsv)?;

  writer.write_record(["x", "f(x)", "g(x)"])?;

  for (x, f, g) in izip!(&result.f_x_values, &result.f_y_values, &result.g_y_values) {
    writer.write_record(&[x.to_string(), f.to_string(), g.to_string()])?;
  }

  writer
    .finish()
    .wrap_err_with(|| format!("When writing TSV file '{tsv_path}'"))?;
  Ok(())
}

fn write_convolution_results_tsv<T>(result: &TestResult<T>, output_dir: &str) -> Result<(), Report>
where
  T: TestCase,
{
  let tsv_path = format!("{output_dir}/convolution_results.tsv");

  if result.evaluation_grid.len() != result.expected_values.len() {
    return make_error!(
      "evaluation_grid length ({}) != expected_values length ({})",
      result.evaluation_grid.len(),
      result.expected_values.len()
    );
  }

  if result.evaluation_grid.len() != result.actual_values.len() {
    return make_error!(
      "evaluation_grid length ({}) != actual_values length ({})",
      result.evaluation_grid.len(),
      result.actual_values.len()
    );
  }

  let mut writer = CsvWriter::create(&tsv_path, TableFormat::Tsv)?;

  writer.write_record(["t", "expected", "actual", "absolute_error", "relative_error"])?;

  for (t, &expected, &actual) in izip!(&result.evaluation_grid, &result.expected_values, &result.actual_values) {
    let abs_error = (actual - expected).abs();
    let rel_error = if is_negligible(expected) {
      0.0
    } else {
      abs_error / expected.abs()
    };

    writer.write_record(&[
      t.to_string(),
      expected.to_string(),
      actual.to_string(),
      abs_error.to_string(),
      rel_error.to_string(),
    ])?;
  }

  writer
    .finish()
    .wrap_err_with(|| format!("When writing TSV file '{tsv_path}'"))?;
  Ok(())
}

fn write_comparative_summary_tsv<T>(output_dir: &str, outcomes: &[TestRunOutcome<T>]) -> Result<(), Report>
where
  T: TestCase,
{
  let successes = outcomes.iter().filter_map(TestRunOutcome::success).collect_vec();

  if successes.is_empty() {
    return Ok(());
  }

  let algorithms: Vec<_> = successes
    .iter()
    .map(|r| r.algorithm.as_str())
    .unique()
    .sorted()
    .collect();

  let grouped_by_test_case: BTreeMap<&str, Vec<&TestResult<T>>> = successes
    .iter()
    .copied()
    .into_group_map_by(|r| r.test_case.name())
    .into_iter()
    .collect();

  fs::create_dir_all(output_dir).wrap_err_with(|| format!("When creating directory '{output_dir}'"))?;
  let tsv_path = format!("{output_dir}/comparative_summary.tsv");

  let mut writer = CsvWriter::create(&tsv_path, TableFormat::Tsv)?;

  let headers = algorithms
    .iter()
    .flat_map(|algo| ["time_ms", "r2", "rmse", "correlation", "mass_error"].map(|column| format!("{algo}_{column}")));
  writer.write_record(chain(["test_case".to_owned()], headers))?;

  for (test_case_name, results) in &grouped_by_test_case {
    let results_by_algo: BTreeMap<&str, &TestResult<T>> = results.iter().map(|r| (r.algorithm.as_str(), *r)).collect();

    let mut row = vec![(*test_case_name).to_owned()];

    for algo in &algorithms {
      if let Some(result) = results_by_algo.get(algo) {
        let metrics = &result.metrics.aggregate.domain_agreement.quality_metrics;
        row.extend(
          [
            result.execution_time_ms,
            metrics.r_squared,
            metrics.rmse,
            metrics.correlation,
            metrics.mass_error,
          ]
          .map(|value| value.to_string()),
        );
      } else {
        row.extend([""; 5].map(str::to_owned));
      }
    }

    writer.write_record(&row)?;
  }

  writer
    .finish()
    .wrap_err_with(|| format!("When writing TSV file '{tsv_path}'"))?;
  Ok(())
}
