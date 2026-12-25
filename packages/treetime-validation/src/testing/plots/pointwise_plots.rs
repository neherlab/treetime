use crate::testing::framework::results::TestResult;
use crate::testing::framework::test_case::TestCase;
use crate::testing::plots::utils::{
  draw_zero_line, expand_range, finite_max_from_zero, finite_points, max_from_zero, min_max, padded_x_range, panel,
  points,
};
use eyre::Report;
use plotters::coord::Shift;
use plotters::prelude::*;

pub(crate) fn plot_pointwise_error_profiles<T>(
  result: &TestResult<T>,
  root: &DrawingArea<SVGBackend<'_>, Shift>,
) -> Result<(), Report>
where
  T: TestCase,
{
  root.fill(&WHITE)?;

  let areas = root.split_evenly((2, 2));
  let errors = &result.metrics.pointwise.errors;
  let x = &result.evaluation_grid;
  let x_range = padded_x_range(x);

  let mut chart = panel(
    &areas[0],
    "Absolute Error",
    x_range,
    expand_range(0.0, max_from_zero(&errors.absolute)),
  )?;
  chart.draw_series(LineSeries::new(points(x, &errors.absolute), RED.stroke_width(2)))?;

  let mut chart = panel(
    &areas[1],
    "Relative Error",
    x_range,
    expand_range(0.0, finite_max_from_zero(&errors.relative)),
  )?;
  chart.draw_series(LineSeries::new(
    finite_points(x, &errors.relative),
    BLUE.stroke_width(2),
  ))?;

  let (min_signed, max_signed) = min_max(&errors.signed);
  let mut chart = panel(
    &areas[2],
    "Signed Error (bias)",
    x_range,
    expand_range(min_signed, max_signed),
  )?;
  chart.draw_series(LineSeries::new(points(x, &errors.signed), GREEN.stroke_width(2)))?;
  draw_zero_line(&mut chart, x_range)?;

  let mut chart = panel(
    &areas[3],
    "Logarithmic Error (tails)",
    x_range,
    expand_range(0.0, finite_max_from_zero(&errors.logarithmic)),
  )?;
  chart.draw_series(LineSeries::new(
    finite_points(x, &errors.logarithmic),
    MAGENTA.stroke_width(2),
  ))?;
  Ok(())
}

pub(crate) fn plot_derivative_errors<T>(
  result: &TestResult<T>,
  root: &DrawingArea<SVGBackend<'_>, Shift>,
) -> Result<(), Report>
where
  T: TestCase,
{
  root.fill(&WHITE)?;

  let areas = root.split_evenly((1, 2));
  let structural = &result.metrics.pointwise.structural;
  let x = &result.evaluation_grid;
  let x_range = padded_x_range(x);

  for (area, caption, values, color) in [
    (&areas[0], "First Derivative Error", &structural.first_derivative, RED),
    (
      &areas[1],
      "Second Derivative Error",
      &structural.second_derivative,
      BLUE,
    ),
  ] {
    let mut chart = panel(area, caption, x_range, expand_range(0.0, max_from_zero(values)))?;
    chart.draw_series(LineSeries::new(points(x, values), color.stroke_width(2)))?;
  }
  Ok(())
}
