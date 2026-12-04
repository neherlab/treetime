use crate::gtr::brent_bracketed::BrentBracketed;
use crate::{make_internal_report, make_report};
use argmin::core::{CostFunction, Error, Executor, State, TerminationReason};
use eyre::Report;
use std::cell::Cell;
use std::f64::consts::GOLDEN_RATIO;

const MAX_ITER: u64 = 100;

pub(crate) const STEP_GROWTH: f64 = GOLDEN_RATIO;

pub(crate) fn minimize_with_expanding_bracket(
  range: &SearchRange,
  start: f64,
  start_cost: Option<f64>,
  cost: impl Fn(f64) -> Result<f64, Report>,
) -> Result<Minimum, Report> {
  let evaluations = Cell::new(0_usize);
  let counted = |x: f64| -> Result<f64, Report> {
    evaluations.set(evaluations.get() + 1);
    cost(x)
  };
  let start = match start_cost {
    Some(f) if (range.lower..=range.upper).contains(&start) => Point { x: start, f },
    _ => Point::at(range.clamp(start), &counted)?,
  };
  let (point, at, outer) = match bracket_minimum(range, start, &counted)? {
    Bracket::End(point, end) => (point, MinimumAt::End(end), None),
    Bracket::Interior { a, b, c } => (
      minimize_in_bracket(range, a.x, b, c.x, &counted)?,
      MinimumAt::Interior,
      Some(OuterCosts { a: a.f, c: c.f }),
    ),
  };
  Ok(Minimum {
    x: point.x,
    cost: point.f,
    at,
    outer,
    evaluations: evaluations.get(),
  })
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Minimum {
  pub(crate) x: f64,
  pub(crate) cost: f64,
  pub(crate) at: MinimumAt,
  pub(crate) outer: Option<OuterCosts>,
  pub(crate) evaluations: usize,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct OuterCosts {
  pub(crate) a: f64,
  pub(crate) c: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MinimumAt {
  Interior,
  End(RangeEnd),
}

fn bracket_minimum(
  range: &SearchRange,
  start: Point,
  cost: &impl Fn(f64) -> Result<f64, Report>,
) -> Result<Bracket, Report> {
  if start.x <= range.lower {
    return bracket_from_end(range, start, RangeEnd::Lower, cost);
  }
  if start.x >= range.upper {
    return bracket_from_end(range, start, RangeEnd::Upper, cost);
  }
  let above = step_from(range, start, 1.0, range.step, cost)?;
  if above.f < start.f {
    return expand(range, start, above, cost);
  }
  let below = step_from(range, start, -1.0, range.step, cost)?;
  if below.f < start.f {
    return expand(range, start, below, cost);
  }
  Ok(Bracket::Interior {
    a: below,
    b: start,
    c: above,
  })
}

fn bracket_from_end(
  range: &SearchRange,
  at_end: Point,
  end: RangeEnd,
  cost: &impl Fn(f64) -> Result<f64, Report>,
) -> Result<Bracket, Report> {
  let inward = match end {
    RangeEnd::Lower => 1.0,
    RangeEnd::Upper => -1.0,
  };
  let near = step_from(range, at_end, inward, range.abs_tol, cost)?;
  if at_end.f <= near.f {
    return Ok(Bracket::End(at_end, end));
  }
  let far = step_from(range, at_end, inward, range.step, cost)?;
  if far.f < near.f {
    expand(range, near, far, cost)
  } else {
    Ok(Bracket::Interior {
      a: at_end,
      b: near,
      c: far,
    })
  }
}

fn step_from(
  range: &SearchRange,
  start: Point,
  direction: f64,
  step: f64,
  cost: &impl Fn(f64) -> Result<f64, Report>,
) -> Result<Point, Report> {
  Point::at(range.clamp(start.x + direction * step), cost)
}

#[expect(
  clippy::float_cmp,
  clippy::while_float,
  reason = "the expansion clamps each step to the range end, so it reaches the end exactly"
)]
fn expand(
  range: &SearchRange,
  start: Point,
  downhill: Point,
  cost: &impl Fn(f64) -> Result<f64, Report>,
) -> Result<Bracket, Report> {
  let end = if downhill.x > start.x {
    RangeEnd::Upper
  } else {
    RangeEnd::Lower
  };
  let bound = range.end(end);
  let (mut previous, mut current) = (start, downhill);
  while current.x != bound {
    let x = current.x + STEP_GROWTH * (current.x - previous.x);
    let next = Point::at(range.clamp(x), cost)?;
    if next.f >= current.f {
      return Ok(Bracket::Interior {
        a: previous,
        b: current,
        c: next,
      });
    }
    (previous, current) = (current, next);
  }
  resolve_end(range, current, end, previous, cost)
}

fn resolve_end(
  range: &SearchRange,
  at_end: Point,
  end: RangeEnd,
  inner: Point,
  cost: &impl Fn(f64) -> Result<f64, Report>,
) -> Result<Bracket, Report> {
  let offset = range.abs_tol.min((inner.x - at_end.x).abs() / 2.0);
  let near = Point::at(at_end.x + (inner.x - at_end.x).signum() * offset, cost)?;
  if at_end.f <= near.f {
    Ok(Bracket::End(at_end, end))
  } else {
    Ok(Bracket::Interior {
      a: at_end,
      b: near,
      c: inner,
    })
  }
}

fn minimize_in_bracket(
  range: &SearchRange,
  a: f64,
  b: Point,
  c: f64,
  cost: &impl Fn(f64) -> Result<f64, Report>,
) -> Result<Point, Report> {
  let solver = BrentBracketed::builder()
    .xa(a)
    .xb(b.x)
    .xc(c)
    .fxb(b.f)
    .abs_tol(range.abs_tol)
    .build();
  let bracket_cost = BracketCost { cost };
  let res = Executor::new(&bracket_cost, solver)
    .configure(|cfg| cfg.max_iters(MAX_ITER))
    .run()
    .map_err(|e| make_report!("Minimization in the bracket [{a}, {c}] failed: {e}"))?;
  let state = res.state();
  let x = state
    .best_param
    .ok_or_else(|| make_internal_report!("Minimization in the bracket [{a}, {c}] finished without a best parameter"))?;
  match state.get_termination_reason() {
    Some(TerminationReason::SolverConverged | TerminationReason::MaxItersReached) => {
      Ok(Point { x, f: state.best_cost })
    },
    reason => Err(make_internal_report!(
      "Minimization in the bracket [{a}, {c}] stopped for an unexpected reason: {reason:?}"
    )),
  }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct SearchRange {
  pub(crate) lower: f64,
  pub(crate) upper: f64,
  pub(crate) step: f64,
  pub(crate) abs_tol: f64,
}

impl SearchRange {
  pub(crate) fn clamp(&self, x: f64) -> f64 {
    x.clamp(self.lower, self.upper)
  }

  pub(crate) const fn end(&self, end: RangeEnd) -> f64 {
    match end {
      RangeEnd::Lower => self.lower,
      RangeEnd::Upper => self.upper,
    }
  }
}

enum Bracket {
  End(Point, RangeEnd),
  Interior { a: Point, b: Point, c: Point },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RangeEnd {
  Lower,
  Upper,
}

impl RangeEnd {
  pub(crate) const fn opposite(self) -> Self {
    match self {
      Self::Lower => Self::Upper,
      Self::Upper => Self::Lower,
    }
  }
}

#[derive(Clone, Copy, Debug)]
struct Point {
  x: f64,
  f: f64,
}

impl Point {
  fn at(x: f64, cost: &impl Fn(f64) -> Result<f64, Report>) -> Result<Self, Report> {
    Ok(Self { x, f: cost(x)? })
  }
}

impl<F> CostFunction for &BracketCost<'_, F>
where
  F: Fn(f64) -> Result<f64, Report>,
{
  type Param = f64;
  type Output = f64;

  fn cost(&self, x: &Self::Param) -> Result<Self::Output, Error> {
    (self.cost)(*x).map_err(|e| Error::msg(format!("{e:#}")))
  }
}

struct BracketCost<'a, F> {
  cost: &'a F,
}
