use crate::testing::framework::results::TestResult;
use crate::testing::framework::test_case::TestCase;
use crate::testing::plots::utils::{
  LABEL_FONT, draw_zero_line, expand_range, finite_max_from_zero, finite_points, max_from_zero, min_max,
  padded_x_range, panel, points,
};
use eyre::Report;
use plotters::coord::Shift;
use plotters::prelude::*;

pub(crate) fn plot_spatial_profiles<T>(
  result: &TestResult<T>,
  root: &DrawingArea<SVGBackend<'_>, Shift>,
) -> Result<(), Report>
where
  T: TestCase,
{
  root.fill(&WHITE)?;

  let areas = root.split_evenly((2, 2));
  let sp = &result.metrics.spatial;
  let x = &result.evaluation_grid;
  let x_range = padded_x_range(x);

  for (area, caption, values, color) in [
    (&areas[0], "Sliding Window RMS Error", &sp.windowed.sliding_rms, RED),
    (&areas[1], "Sliding Window Max Error", &sp.windowed.sliding_max, BLUE),
  ] {
    let mut chart = panel(area, caption, x_range, expand_range(0.0, max_from_zero(values)))?;
    chart.draw_series(LineSeries::new(points(x, values), color.stroke_width(2)))?;
  }

  let cumulative = &sp.cumulative.cumulative_error;
  let (min_cum, max_cum) = min_max(cumulative);
  let mut chart = panel(&areas[2], "Cumulative Error", x_range, expand_range(min_cum, max_cum))?;
  chart.draw_series(LineSeries::new(points(x, cumulative), GREEN.stroke_width(2)))?;
  draw_zero_line(&mut chart, x_range)?;

  let regional = &sp.regional;
  let max_y =
    finite_max_from_zero(&regional.peak_region_errors).max(finite_max_from_zero(&regional.tail_region_errors));
  let mut chart = panel(
    &areas[3],
    "Peak & Tail Region Errors",
    x_range,
    expand_range(0.0, max_y),
  )?;
  for (label, values, color) in [
    ("Peak region", &regional.peak_region_errors, MAGENTA),
    ("Tail region", &regional.tail_region_errors, CYAN),
  ] {
    chart
      .draw_series(LineSeries::new(finite_points(x, values), color.stroke_width(2)))?
      .label(label)
      .legend(move |(x, y)| PathElement::new(vec![(x, y), (x + 10, y)], color.stroke_width(2)));
  }
  chart
    .configure_series_labels()
    .label_font(LABEL_FONT)
    .border_style(BLACK)
    .background_style(WHITE.mix(0.8))
    .draw()?;
  Ok(())
}
