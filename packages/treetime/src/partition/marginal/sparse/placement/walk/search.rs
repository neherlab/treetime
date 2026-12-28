//! Exhaustive calibration oracle. Replay identical geometries across partitions
//! at shared physical lengths. Filtering and shortlists are evaluated afterwards.
use super::*;
use std::cell::{Cell, RefCell};

pub(super) const EPS: f64 = 1e-9;

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum Kind {
  Stay,
  Retained,
  Interior,
  Parent,
  Child,
}

#[derive(Default, Clone, Copy)]
pub(super) struct Counts {
  shared: usize,
  private: usize,
  added: usize,
  sites: usize,
}

// The original pendant history provides a fixed, locally available
// threshold. Keep sites zero so this never changes the fitted stay seed.
pub(super) fn stem_cost(w: &Walk<'_>, stem: GraphEdgeKey) -> Counts {
  Counts {
    added: w.paths.subs(stem).len(),
    ..Default::default()
  }
}

// On a substitution P -> C, S=C supports the upper segment, S=P the
// lower. A third allele costs one extra change for an interior junction.
pub(super) fn counts(
  w: &Walk<'_>,
  cut: &Cut,
  child: GraphNodeKey,
  edge: GraphEdgeKey,
  gaps: &[(usize, usize)],
  kind: Kind,
) -> Counts {
  if kind == Kind::Stay {
    return Counts::default();
  }
  let missing = range_union(&[
    w.missing(child).to_vec(),
    w.missing(cut.detached).to_vec(),
    gaps.to_vec(),
  ]);
  let mut c = Counts {
    sites: w.fit.partition.length - missing.iter().map(|(a, b)| b - a).sum::<usize>(),
    ..Default::default()
  };
  c.added = cut
    .changes
    .subs
    .keys()
    .filter(|&&pos| !range_contains(&missing, pos))
    .count();
  for sub in w.paths.subs(edge) {
    if range_contains(&missing, sub.pos()) {
      continue;
    }
    match cut.changes.subs.get(&sub.pos()) {
      None => {
        c.shared += 1;
        if kind == Kind::Parent {
          c.added += 1
        }
      },
      Some(diff) => {
        c.private += 1;
        if diff.qry() == sub.reff() && kind != Kind::Child {
          c.added -= 1
        }
      },
    }
  }
  c
}

#[derive(Default)]
pub(super) struct Plan {
  index: Cell<usize>,
  trace: Option<breakdown::Trace>,
  initial: RefCell<Vec<(Split, Kind, Counts)>>,
  lengths: Vec<Split>,
}
impl Plan {
  pub(super) fn trace(&self) -> Option<&breakdown::Trace> {
    self.trace.as_ref().filter(|t| t.select(self.index.get() - 1))
  }
  pub(super) fn reset(&self) {
    self.index.set(0)
  }
  pub(super) fn next(&self, s: Split, k: Kind, counts: impl FnOnce() -> Counts) -> Split {
    let i = self.index.get();
    self.index.set(i + 1);
    if !self.lengths.is_empty() {
      return self.lengths[i];
    }
    let mut initial = self.initial.borrow_mut();
    let c = counts();
    if i == initial.len() {
      initial.push((s, k, c))
    } else {
      let (_, kind, total) = &mut initial[i];
      assert_eq!(*kind, k);
      total.shared += c.shared;
      total.private += c.private;
      total.added += c.added;
      total.sites += c.sites;
    }
    s
  }
}

fn flatten(scores: &history::Scores) -> Vec<f64> {
  scores
    .trials
    .iter()
    .flat_map(|(_, _, b)| [Some(b.split), b.at_parent, b.at_child].into_iter().flatten())
    .collect()
}

pub(super) fn calibrate(
  walk: &history::PartitionWalk<'_>,
  key: GraphNodeKey,
  radius: usize,
  length: usize,
  cancel: &dyn Cancel,
) -> Result<Vec<(Split, f64)>, Report> {
  let mut plan = Plan::default();
  let run = |p: &Plan| walk.replay(key, radius, cancel, false, Method::Fresh, false, Some(p));
  let reference = run(&plan)?;
  let fixed = flatten(&reference);
  let geometry = plan.initial.take();
  ensure!(geometry.len() == fixed.len(), "Inconsistent trial layout");
  let unit = 1. / length.to_f64_exact();
  plan.lengths = geometry
    .iter()
    .map(|&(mut s, k, c)| {
      if k == Kind::Interior && c.shared + c.private > 0 {
        s.upper = s.original * c.shared.to_f64_exact() / (c.shared + c.private).to_f64_exact();
        s.lower = s.original - s.upper;
      }
      if c.sites > 0 {
        s.pendant = c.added.to_f64_exact() / c.sites.to_f64_exact()
      }
      s
    })
    .collect();
  let seeded = flatten(&run(&plan)?);
  let mut fitted = seeded.clone();
  for (i, score) in fitted.iter_mut().enumerate() {
    if fixed[i] >= *score {
      *score = fixed[i];
      plan.lengths[i] = geometry[i].0
    }
  }
  // Coordinate pattern search. Keep the denominator and endpoint zeros
  // fixed. Each direction starts from the same incumbent for this axis.
  for scale in [1., 0.5, 0.25, 0.125] {
    for axis in 0..3 {
      let base = plan.lengths.clone();
      let mut best = base.clone();
      for sign in [-1., 1.] {
        plan.lengths.clone_from(&base);
        for (s, (_, kind, _)) in plan.lengths.iter_mut().zip(&geometry) {
          let x = match axis {
            0 if !matches!(kind, Kind::Retained | Kind::Parent) => &mut s.upper,
            1 if !matches!(kind, Kind::Retained | Kind::Child) => &mut s.lower,
            2 => &mut s.pendant,
            _ => continue,
          };
          *x = (*x + sign * scale * x.max(unit)).max(0.);
        }
        for (i, value) in flatten(&run(&plan)?).into_iter().enumerate() {
          if value > fitted[i] {
            fitted[i] = value;
            best[i] = plan.lengths[i]
          }
        }
      }
      plan.lengths = best;
    }
  }
  let mut order: Vec<_> = (1..geometry.len()).collect();
  order.sort_by(|&a, &b| seeded[b].total_cmp(&seeded[a]));
  let gain = |ids: &[usize], scores: &[f64]| ids.iter().map(|&i| scores[i] - scores[0]).fold(0., f64::max);
  let optimum = gain(&order, &fitted);
  let min = order
    .iter()
    .filter(|&&i| geometry[i].2.sites > 0)
    .map(|&i| geometry[i].2.added)
    .min()
    .unwrap_or(0);
  // Preserve DFS order. One line per target edge, with the interior
  // first and any canonical vertex alternatives immediately following.
  let mut i = 0;
  let mut winner = None;
  for (child, depth, budget) in &reference.trials {
    let interior = i;
    let mut line = format!("SPRPATH {key:?} {radius} {child:?} {depth}");
    for _ in 0..1 + usize::from(budget.at_parent.is_some()) + usize::from(budget.at_child.is_some()) {
      let (_, kind, c) = geometry[i];
      if optimum > EPS && fitted[i] - fitted[0] >= optimum - EPS && winner.is_none_or(|(d, _, _, _)| *depth < d) {
        winner = Some((*depth, i, interior, *child));
      }
      line.push_str(&format!(" {kind:?},{},{},{}", c.added, c.sites, fitted[i] - fitted[0]));
      i += 1;
    }
    println!("{line}");
  }
  for slack in [0, 1, 2, 4, 8, 16, 32, usize::MAX] {
    let kept: Vec<_> = order
      .iter()
      .copied()
      .filter(|&i| geometry[i].2.added <= min.saturating_add(slack))
      .collect();
    let loss = optimum - gain(&kept, &fitted);
    let shortlist = optimum - gain(&kept[..kept.len().min(4)], &fitted);
    println!(
      "SPR5 {key:?} {radius} {slack} {} {} {} {} {optimum} {loss} {shortlist}",
      order.len(),
      kept.len(),
      gain(&order, &fixed),
      gain(&order, &seeded)
    );
  }
  if let Some((_, winner, interior, child)) = winner {
    for (label, base) in [("stay", 0), ("interior", interior)] {
      if label == "interior" && (interior == 0 || winner == interior) {
        continue;
      }
      plan.trace = Some(breakdown::Trace::new(base, winner));
      run(&plan)?;
      plan.trace.as_ref().unwrap().rewind();
      run(&plan)?;
      let result = plan.trace.take().unwrap().finish(fitted[winner] - fitted[base])?;
      println!("SPRDELTA {key:?} {radius} {child:?} {label} {result}");
    }
  }
  Ok(plan.lengths.into_iter().zip(fitted).collect())
}
