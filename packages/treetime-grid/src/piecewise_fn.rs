use eyre::Report;
use ndarray::{Array1, array};
use treetime_utils::make_error;

#[derive(Debug, Clone)]
pub struct PiecewiseFnBase {
  breakpoints: Array1<f64>,
  values: Array1<f64>,
}

impl PiecewiseFnBase {
  pub(crate) fn new(breakpoints: Array1<f64>, values: Array1<f64>) -> Result<Self, Report> {
    if !(breakpoints.iter().all(|breakpoint| breakpoint.is_finite()) && breakpoints.iter().is_sorted_by(|a, b| a < b)) {
      return make_error!(
        "Breakpoints of a piecewise function must be finite and strictly ascending, got {breakpoints}"
      );
    }
    if !values.iter().all(|value| value.is_finite()) {
      return make_error!("Values of a piecewise function must be finite, got {values}");
    }
    Ok(Self { breakpoints, values })
  }

  pub(crate) fn constant(value: f64) -> Self {
    Self {
      breakpoints: array![],
      values: array![value],
    }
  }

  pub(crate) fn breakpoints(&self) -> &Array1<f64> {
    &self.breakpoints
  }

  pub(crate) fn values(&self) -> &Array1<f64> {
    &self.values
  }
}
