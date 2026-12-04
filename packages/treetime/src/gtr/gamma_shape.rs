use crate::gtr::expanding_bracket::{Minimum, SearchRange, minimize_with_expanding_bracket};
use crate::gtr::gamma::{GAMMA_SHAPE_MAX, GAMMA_SHAPE_MIN};
use eyre::Report;
use treetime_primitives::LogLh;

const SHAPE_ABS_TOL: f64 = 1e-4;

const SHAPE_STEP: f64 = 0.1;

pub(crate) fn optimize_gamma_shape(
  start: f64,
  log_lh: impl Fn(f64) -> Result<LogLh, Report>,
) -> Result<ShapeEstimate, Report> {
  let range = SearchRange {
    lower: GAMMA_SHAPE_MIN.ln(),
    upper: GAMMA_SHAPE_MAX.ln(),
    step: SHAPE_STEP,
    abs_tol: SHAPE_ABS_TOL,
  };
  let Minimum { x, evaluations, .. } = minimize_with_expanding_bracket(&range, start.ln(), |log_shape| {
    Ok(-log_lh(shape_at(log_shape))?.value())
  })?;
  Ok(ShapeEstimate {
    shape: shape_at(x),
    evaluations,
  })
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct ShapeEstimate {
  pub(crate) shape: f64,
  pub(crate) evaluations: usize,
}

fn shape_at(log_shape: f64) -> f64 {
  log_shape.exp().clamp(GAMMA_SHAPE_MIN, GAMMA_SHAPE_MAX)
}
