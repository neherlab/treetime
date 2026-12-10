use crate::cancel::Cancel;
use crate::progress::StageSink;
use eyre::Report;
use std::cell::Cell;
use treetime_utils::cast::ToF64Exact;

const REPORTS_PER_PHASE: usize = 100;

pub(crate) const START: Span = Span { start: 0.0, end: 0.4 };
pub(crate) const REFINE: Span = Span { start: 0.4, end: 0.95 };
pub(crate) const FINISH: Span = Span { start: 0.95, end: 1.0 };

#[derive(Clone, Copy)]
pub(crate) struct Monitor<'a> {
  cancel: &'a dyn Cancel,
  stages: Option<&'a dyn StageSink>,
}

impl<'a> Monitor<'a> {
  pub(crate) fn new(cancel: &'a dyn Cancel, stages: &'a dyn StageSink) -> Self {
    Self {
      cancel,
      stages: Some(stages),
    }
  }

  pub(crate) fn cancel(&self) -> &'a dyn Cancel {
    self.cancel
  }

  pub(crate) fn phase(&self, stage: impl Into<String>, span: Span) -> Phase<'a> {
    Phase {
      cancel: self.cancel,
      stages: self.stages,
      stage: stage.into(),
      span,
      tick: Cell::new(None),
    }
  }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Span {
  start: f64,
  end: f64,
}

impl Span {
  pub(crate) fn part(self, index: usize, count: usize) -> Self {
    let width = (self.end - self.start) / count.max(1).to_f64_exact();
    Self {
      start: self.start + width * index.to_f64_exact(),
      end: self.start + width * (index + 1).to_f64_exact(),
    }
  }

  fn at(self, fraction: f64) -> f64 {
    self.start + (self.end - self.start) * fraction
  }
}

pub(crate) struct Phase<'a> {
  cancel: &'a dyn Cancel,
  stages: Option<&'a dyn StageSink>,
  stage: String,
  span: Span,
  tick: Cell<Option<usize>>,
}

impl<'a> Phase<'a> {
  pub(crate) fn silent(cancel: &'a dyn Cancel) -> Self {
    Self {
      cancel,
      stages: None,
      stage: String::new(),
      span: START,
      tick: Cell::new(None),
    }
  }

  pub(crate) fn cancel(&self) -> &'a dyn Cancel {
    self.cancel
  }

  pub(crate) fn step(&self, done: usize, total: usize) -> Result<(), Report> {
    self.cancel.check()?;
    let Some(stages) = self.stages else {
      return Ok(());
    };
    let total = total.max(1);
    let done = done.min(total);
    let tick = (done * REPORTS_PER_PHASE).div_euclid(total);
    if self.tick.replace(Some(tick)) != Some(tick) {
      let fraction = self.span.at(done.to_f64_exact() / total.to_f64_exact());
      stages.report(&self.stage, fraction, &format!("{done} of {total}"));
    }
    Ok(())
  }
}
