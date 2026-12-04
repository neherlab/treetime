use crate::gtr::expanding_bracket::{Minimum, SearchRange, minimize_with_expanding_bracket};
use crate::gtr::gamma::{GAMMA_SHAPE_MAX, GAMMA_SHAPE_MIN};
use crate::make_internal_report;
use eyre::Report;
use std::cell::RefCell;
use treetime_primitives::LogLh;

const SHAPE_ABS_TOL: f64 = 1e-4;

const SHAPE_STEP: f64 = 0.1;

pub(crate) fn optimize_gamma_shape(
  start: f64,
  start_log_lhs: Option<&[LogLh]>,
  log_lhs: impl Fn(f64) -> Result<Vec<LogLh>, Report>,
) -> Result<ShapeEstimate, Report> {
  let evaluated = RefCell::new(vec![]);
  let start_cost = start_log_lhs.map(|start_log_lhs| -start_log_lhs.iter().copied().sum::<LogLh>().value());
  let Minimum { x, evaluations, .. } =
    minimize_with_expanding_bracket(&shape_range(), start.ln(), start_cost, |log_shape| {
      let log_lhs = log_lhs(shape_at(log_shape))?;
      let total: LogLh = log_lhs.iter().copied().sum();
      evaluated.borrow_mut().push(Evaluated { log_shape, log_lhs });
      Ok(-total.value())
    })?;
  let log_lhs = chosen_log_lhs(evaluated.into_inner(), x, start.ln(), start_log_lhs)?;
  Ok(ShapeEstimate {
    shape: shape_at(x),
    evaluations,
    log_lhs,
  })
}

#[derive(Clone, Debug)]
pub(crate) struct ShapeEstimate {
  pub(crate) shape: f64,
  pub(crate) evaluations: usize,
  pub(crate) log_lhs: Vec<LogLh>,
}

pub(crate) fn shape_range() -> SearchRange {
  SearchRange {
    lower: GAMMA_SHAPE_MIN.ln(),
    upper: GAMMA_SHAPE_MAX.ln(),
    step: SHAPE_STEP,
    abs_tol: SHAPE_ABS_TOL,
  }
}

pub(crate) fn shape_at(log_shape: f64) -> f64 {
  log_shape.exp().clamp(GAMMA_SHAPE_MIN, GAMMA_SHAPE_MAX)
}

#[expect(
  clippy::float_cmp,
  reason = "the search returns one of the points that it evaluated or its start, bit for bit"
)]
fn chosen_log_lhs(
  evaluated: Vec<Evaluated>,
  chosen: f64,
  start: f64,
  start_log_lhs: Option<&[LogLh]>,
) -> Result<Vec<LogLh>, Report> {
  evaluated
    .into_iter()
    .rev()
    .find(|evaluated| evaluated.log_shape == chosen)
    .map(|evaluated| evaluated.log_lhs)
    .or_else(|| start_log_lhs.filter(|_| chosen == start).map(<[LogLh]>::to_vec))
    .ok_or_else(|| {
      make_internal_report!("The gamma shape search chose ln shape {chosen}, a point that it never evaluated")
    })
}

#[derive(Clone, Debug)]
struct Evaluated {
  log_shape: f64,
  log_lhs: Vec<LogLh>,
}
