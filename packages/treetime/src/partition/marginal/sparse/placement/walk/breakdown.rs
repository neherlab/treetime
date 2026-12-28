//! Attribute the fitted difference using the same sparse likelihood evaluator.
//! First collect connected intervals in both geometries. Replay once more
//! with S masked everywhere, then visible only on each disjoint class.
use super::super::prune::recovery_sources;
use super::*;
use std::cell::{Cell, RefCell};

type Ranges = Vec<(usize, usize)>;

#[derive(Default)]
struct Parts {
  common: usize,
  unique: usize,
  target: f64,
  shared: f64,
  exclusive: f64,
}

pub(super) struct Trace {
  ids: [usize; 2],
  side: Cell<usize>,
  cursor: Cell<Option<usize>>,
  masks: RefCell<Vec<Ranges>>,
  parts: RefCell<[Parts; 2]>,
}

impl Trace {
  pub(super) fn new(base: usize, winner: usize) -> Self {
    Self {
      ids: [base, winner],
      side: Cell::default(),
      cursor: Cell::default(),
      masks: RefCell::default(),
      parts: RefCell::default(),
    }
  }

  pub(super) fn select(&self, i: usize) -> bool {
    let Some(side) = self.ids.iter().position(|&id| i == id) else {
      return false;
    };
    self.side.set(side);
    true
  }

  pub(super) fn rewind(&self) {
    self.cursor.set(Some(0))
  }

  pub(super) fn record(
    &self,
    w: &Walk<'_>,
    detached: GraphNodeKey,
    child: GraphNodeKey,
    gaps: &[(usize, usize)],
    total: f64,
    score: impl Fn(&[(usize, usize)]) -> Result<f64, Report>,
  ) -> Result<(), Report> {
    let side = self.side.get();
    let Some(i) = self.cursor.get() else {
      // Coverage of the remaining tree excludes evidence from S even
      // where the upward product retains a neutral fitted row.
      let prune = Prune::new(w.schedule, detached)?;
      let view = prune.coverage(w.fit, w.schedule)?;
      let available = range_difference(&[(0, w.fit.partition.length)], w.missing(detached));
      let available = range_difference(&available, gaps);
      let covered = range_difference(&available, view.missing(child));
      let pending = range_difference(&available, &covered);
      let mut ranges = vec![covered];
      recovery_sources(
        child,
        pending,
        |k| prune.parent(w.schedule, w.lengths, w.fit.partition.total_length, k),
        |k| view.missing(k),
        w.fit,
        |_, _, r| {
          ranges.push(r.to_vec());
          Ok(())
        },
      )?;
      let mut masks = self.masks.borrow_mut();
      ensure!(masks.len() % 2 == side, "Unexpected geometry order");
      masks.push(range_union(&ranges));
      return Ok(());
    };
    let masks = self.masks.borrow();
    ensure!(i % 2 == side && i < masks.len(), "Unexpected replay order");
    self.cursor.set(Some(i + 1));
    let unique = range_difference(&masks[i], &masks[i ^ 1]);
    let common = range_difference(&masks[i], &unique);
    let target = score(&[])?;
    let shared = score(&common)? - target;
    let exclusive = score(&unique)? - target;
    ensure!(
      (shared + exclusive + target - total).abs() < 1e-7,
      "SPR component mismatch at {child:?}: {shared} + {exclusive} + {target} vs {total}"
    );
    let mut parts = self.parts.borrow_mut();
    let p = &mut parts[side];
    p.common += common.iter().map(|(a, b)| b - a).sum::<usize>();
    p.unique += unique.iter().map(|(a, b)| b - a).sum::<usize>();
    p.target += target;
    p.shared += shared;
    p.exclusive += exclusive;
    Ok(())
  }

  pub(super) fn finish(self, gain: f64) -> Result<String, Report> {
    ensure!(
      self.cursor.get() == Some(self.masks.borrow().len()),
      "Incomplete component replay"
    );
    let [old, new] = self.parts.into_inner();
    let shared = new.shared - old.shared;
    let target = new.target - old.target;
    let lost = -old.exclusive;
    let gained = new.exclusive;
    ensure!(
      old.common == new.common && (shared + target + lost + gained - gain).abs() < 1e-7,
      "Inconsistent SPR gain decomposition"
    );
    Ok(format!(
      "{} {} {} {shared} {gained} {lost} {target} {gain}",
      new.common, new.unique, old.unique
    ))
  }
}
