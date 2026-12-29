use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::Array1;
use plotters::coord::Shift;
use plotters::coord::types::RangedCoordf64;
use plotters::prelude::*;
use std::iter::once;
use treetime_charts::font::CHART_FONT_FAMILY;
use treetime_utils::cast::f64_to_usize_saturating;

pub(crate) const LABEL_FONT: (&str, i32) = (CHART_FONT_FAMILY, 12);

pub(crate) fn combined_range(arrays: &[&Array1<f64>]) -> (f64, f64) {
  arrays
    .iter()
    .flat_map(|array| array.iter())
    .minmax()
    .into_option()
    .map_or((0.0, 1.0), |(min, max)| (*min, *max))
}

const TOLERANCE_LABELS: [&str; 3] = ["Strict", "Moderate", "Loose"];

pub(crate) fn tolerance_label(value: f64) -> String {
  let rounded = (value + 0.5).floor();
  match TOLERANCE_LABELS.get(f64_to_usize_saturating(rounded)) {
    Some(label) if rounded >= 0.0 => (*label).to_owned(),
    _ => format!("{value:.1}"),
  }
}

pub(crate) fn panel<'a, 'b>(
  area: &'a DrawingArea<SVGBackend<'b>, Shift>,
  caption: &str,
  (x_min, x_max): (f64, f64),
  (y_min, y_max): (f64, f64),
) -> Result<Panel<'a, 'b>, Report> {
  let mut chart = ChartBuilder::on(area)
    .caption(caption, (CHART_FONT_FAMILY, 20))
    .margin(10)
    .x_label_area_size(30)
    .y_label_area_size(50)
    .build_cartesian_2d(x_min..x_max, y_min..y_max)?;
  chart.configure_mesh().label_style(LABEL_FONT).draw()?;
  Ok(chart)
}

pub(crate) fn draw_zero_line(chart: &mut Panel<'_, '_>, (x_min, x_max): (f64, f64)) -> Result<(), Report> {
  chart.draw_series(once(PathElement::new(
    vec![(x_min, 0.0), (x_max, 0.0)],
    BLACK.stroke_width(1),
  )))?;
  Ok(())
}

pub(crate) type Panel<'a, 'b> = ChartContext<'a, SVGBackend<'b>, Cartesian2d<RangedCoordf64, RangedCoordf64>>;

pub(crate) fn padded_x_range(x: &Array1<f64>) -> (f64, f64) {
  let (min, max) = min_max(x);
  expand_range(min, max)
}

pub(crate) fn expand_range(min_value: f64, max_value: f64) -> (f64, f64) {
  if !min_value.is_finite() || !max_value.is_finite() {
    return (-1.0, 1.0);
  }
  if max_value <= min_value {
    let base = if min_value.abs() > 1.0 { min_value.abs() } else { 1.0 };
    return (min_value - base, max_value + base);
  }
  let span = max_value - min_value;
  let padding = if span * 0.05 < 1e-9 { 1e-9 } else { span * 0.05 };
  (min_value - padding, max_value + padding)
}

pub(crate) fn min_max(values: &Array1<f64>) -> (f64, f64) {
  (
    values.iter().copied().fold(f64::INFINITY, f64::min),
    values.iter().copied().fold(f64::NEG_INFINITY, f64::max),
  )
}

pub(crate) fn max_from_zero(values: &Array1<f64>) -> f64 {
  values.iter().copied().fold(0.0, f64::max)
}

pub(crate) fn finite_max_from_zero(values: &Array1<f64>) -> f64 {
  values.iter().copied().filter(|v| v.is_finite()).fold(0.0, f64::max)
}

pub(crate) fn finite_points<'a>(x: &'a Array1<f64>, y: &'a Array1<f64>) -> impl Iterator<Item = (f64, f64)> + 'a {
  points(x, y).filter(|(_, y)| y.is_finite())
}

pub(crate) fn points<'a>(x: &'a Array1<f64>, y: &'a Array1<f64>) -> impl Iterator<Item = (f64, f64)> + 'a {
  izip!(x, y).map(|(&x, &y)| (x, y))
}
