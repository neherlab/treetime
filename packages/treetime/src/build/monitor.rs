use crate::progress::StageSink;
use std::cell::Cell;
use treetime_utils::cast::ToF64Exact;

const REPORTS_PER_PHASE: usize = 100;

pub(crate) const START: Span = Span { start: 0.0, end: 0.4 };
pub(crate) const REFINE: Span = Span { start: 0.4, end: 0.95 };
pub(crate) const FINISH: Span = Span { start: 0.95, end: 1.0 };

#[derive(Clone, Copy)]
pub(crate) struct Monitor<'a> {
  stages: &'a dyn StageSink,
}

impl<'a> Monitor<'a> {
  pub(crate) fn new(stages: &'a dyn StageSink) -> Self {
    Self { stages }
  }

  pub(crate) fn phase(&self, stage: impl Into<String>, span: Span) -> Phase<'a> {
    Phase {
      progress: Some(StageProgress {
        sink: self.stages,
        name: stage.into(),
        span,
        tick: Cell::new(None),
      }),
    }
  }
}

pub(crate) struct Phase<'a> {
  progress: Option<StageProgress<'a>>,
}

impl Phase<'_> {
  pub(crate) fn silent() -> Self {
    Self { progress: None }
  }

  pub(crate) fn step(&self, done: usize, total: usize) {
    let Some(progress) = &self.progress else {
      return;
    };
    let total = total.max(1);
    let done = done.min(total);
    let tick = (done * REPORTS_PER_PHASE).div_euclid(total);
    if progress.tick.replace(Some(tick)) != Some(tick) {
      let fraction = progress.span.at(done.to_f64_exact() / total.to_f64_exact());
      progress
        .sink
        .report(&progress.name, fraction, &format!("{done} of {total}"));
    }
  }
}

struct StageProgress<'a> {
  sink: &'a dyn StageSink,
  name: String,
  span: Span,
  tick: Cell<Option<usize>>,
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
