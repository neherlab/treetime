#![cfg_attr(
  dylint_lib = "custom",
  expect(debug_remnants, reason = "the validation report is printed to stdout")
)]

use crate::testing::console::console::ValidationConsole;
use crate::testing::console::console_metrics::{MetricCategory, algorithm_metric_categories};
use crate::testing::framework::results::TestRunOutcome;
use crate::testing::framework::summary::TestSummary;
use crate::testing::framework::test_case::TestCase;
use eyre::Report;
use itertools::{Itertools, izip};
use std::collections::BTreeMap;
use treetime_utils::fmt::float::float_to_significant_digits;
use treetime_utils::make_internal_report;

#[expect(clippy::multiple_inherent_impl, reason = "methods are split across files by concern")]
impl ValidationConsole {
  pub(crate) fn print_per_test_case_comparison<T: TestCase>(outcomes: &[TestRunOutcome<T>]) {
    let successes = outcomes.iter().filter_map(TestRunOutcome::success).collect_vec();

    if successes.is_empty() {
      return;
    }

    let algorithms: Vec<_> = successes
      .iter()
      .map(|r| r.algorithm.clone())
      .sorted()
      .dedup()
      .collect_vec();

    if algorithms.len() < 2 {
      return;
    }

    let grouped_by_test_case: BTreeMap<_, Vec<_>> = successes
      .into_iter()
      .into_group_map_by(|result| result.test_case.name().to_owned())
      .into_iter()
      .collect();

    println!("### By Test Case\n");

    let test_case_col_width = grouped_by_test_case
      .keys()
      .map(|name| name.len())
      .max()
      .map_or(20, |w| w.max(20));
    let algo_col_width = algorithms.iter().map(|a| a.len()).max().map_or(12, |w| w.max(12));

    print!("| {:^test_case_col_width$} |", "Test Case");
    for algo in &algorithms {
      print!(" {algo:^algo_col_width$} |");
    }
    println!();

    print!("|{:-^width$}|", "", width = test_case_col_width + 2);
    for _ in &algorithms {
      print!("{:-^width$}|", "", width = algo_col_width + 2);
    }
    println!();

    for (test_case_name, results) in &grouped_by_test_case {
      let results_by_algo: BTreeMap<_, _> = results.iter().map(|r| (r.algorithm.clone(), *r)).collect();

      print!("| {test_case_name:<test_case_col_width$} |");

      for algo in &algorithms {
        if let Some(result) = results_by_algo.get(algo) {
          let r2 = result.metrics.aggregate.domain_agreement.quality_metrics.r_squared;
          let r2_error_ppm = (1.0 - r2) * 1_000_000.0;
          print!(
            " {:>width$} |",
            float_to_significant_digits(r2_error_ppm, 3),
            width = algo_col_width
          );
        } else {
          print!(" {:^width$} |", "N/A", width = algo_col_width);
        }
      }

      println!();
    }

    println!("\n(Values shown: R^2 error in ppm - lower is better)\n");
  }

  pub(crate) fn print_unified_metrics_table<T: TestCase>(
    summary: &TestSummary,
    outcomes: &[TestRunOutcome<T>],
  ) -> Result<(), Report> {
    let grouped_by_algorithm: BTreeMap<_, Vec<_>> = outcomes
      .iter()
      .filter_map(TestRunOutcome::success)
      .into_group_map_by(|result| result.algorithm.clone())
      .into_iter()
      .collect();
    if grouped_by_algorithm.is_empty() {
      return Ok(());
    }

    println!("### By Algorithm\n");

    let tables: Vec<(&str, Vec<MetricCategory>)> = grouped_by_algorithm
      .iter()
      .map(|(algorithm, results)| {
        let algorithm_summary = summary
          .algorithm_summaries
          .iter()
          .find(|s| s.algorithm_name == *algorithm)
          .ok_or_else(|| make_internal_report!("Algorithm summary not found for '{algorithm}'"))?;
        Ok((
          algorithm.as_str(),
          algorithm_metric_categories(algorithm_summary, results)?,
        ))
      })
      .collect::<Result<_, Report>>()?;

    let metric_col_width = "Moderate tolerance pass (min%)".len();
    let col_widths = tables
      .iter()
      .map(|(algorithm, categories)| {
        let value_width = categories
          .iter()
          .flat_map(|c| &c.rows)
          .map(|(_, value)| value.len())
          .max()
          .unwrap_or(0);
        algorithm.len().max(value_width)
      })
      .collect_vec();

    print!("| {:^metric_col_width$} |", "Metric");
    for ((algorithm, _), &width) in izip!(&tables, &col_widths) {
      print!(" {algorithm:^width$} |");
    }
    println!();
    print!("|{:-^width$}|", "", width = metric_col_width + 2);
    for &width in &col_widths {
      print!("{:-^width$}|", "", width = width + 2);
    }
    println!();

    let Some((_, first_categories)) = tables.first() else {
      return Ok(());
    };
    for (c, category) in first_categories.iter().enumerate() {
      let name = category.name;
      print!(
        "| **{name}** {:<width$} |",
        "",
        width = metric_col_width - name.len() - 5
      );
      for &width in &col_widths {
        print!(" {:width$} |", "");
      }
      println!();

      for (r, (label, _)) in category.rows.iter().enumerate() {
        print!("| {label:<metric_col_width$} |");
        for ((_, categories), &width) in izip!(&tables, &col_widths) {
          print!(" {:>width$} |", categories[c].rows[r].1);
        }
        println!();
      }
    }

    println!();
    Ok(())
  }
}
