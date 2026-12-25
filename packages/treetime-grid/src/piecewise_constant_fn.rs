use crate::piecewise_fn::PiecewiseFnBase;
use eyre::Report;
use ndarray::Array1;
use treetime_utils::array::ndarray::partition_point;
use treetime_utils::make_error;

#[derive(Debug, Clone)]
pub struct PiecewiseConstantFn {
  base: PiecewiseFnBase,
}

impl PiecewiseConstantFn {
  pub fn new(breakpoints: Array1<f64>, values: Array1<f64>) -> Result<Self, Report> {
    if values.len() != breakpoints.len() + 1 {
      return make_error!(
        "Piecewise constant function needs one value more than breakpoints, got {} breakpoints and {} values",
        breakpoints.len(),
        values.len()
      );
    }
    Ok(Self {
      base: PiecewiseFnBase::new(breakpoints, values)?,
    })
  }

  pub fn constant(value: f64) -> Self {
    Self {
      base: PiecewiseFnBase::constant(value),
    }
  }

  pub fn breakpoints(&self) -> &Array1<f64> {
    self.base.breakpoints()
  }

  pub fn values(&self) -> &Array1<f64> {
    self.base.values()
  }

  pub fn eval(&self, t: f64) -> f64 {
    let idx = partition_point(self.base.breakpoints(), |&bp| bp <= t);
    self.base.values()[idx]
  }
}
