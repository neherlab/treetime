//! Unnormalised products at a polytomy. Subtract the excluded log factors
//! before normalising or folding. Counting zeros allows removal of the only
//! zero factor, even when the original product would have underflowed.
use super::{Edge, Side};
use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::sparse::message::{FOLD_FLOOR, FOLD_RELATIVE_TOL, is_close_profile};
use crate::partition::marginal::sparse::path_states::ProfileFrame;
use crate::partition::storage::sparse::{INLINE_STATES, SiteProfile, SparseSeqDistribution};
use ndarray::aview_mut1;
use smallvec::{SmallVec, smallvec};
use std::collections::BTreeSet;
use treetime_primitives::AsciiChar;
use treetime_utils::array::softmax_with_log_norm::softmax_with_log_norm_inplace;
use treetime_utils::interval::range::range_contains;

type Ranges = Vec<(usize, usize)>;

struct Product {
  logs: SiteProfile,
  zeros: SmallVec<[usize; INLINE_STATES]>,
  // Upper bound on the change in any log odds from dropping one factor.
  spread: f64,
}

impl Product {
  fn new(n: usize) -> Self {
    Self {
      logs: smallvec![0.0;n],
      zeros: smallvec![0;n],
      spread: 0.0,
    }
  }

  fn add(&mut self, profile: &[f64]) {
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for (i, &p) in profile.iter().enumerate() {
      if p <= 0.0 {
        self.zeros[i] += 1;
        self.spread = f64::INFINITY;
      } else {
        let v = p.ln();
        self.logs[i] += v;
        min = min.min(v);
        max = max.max(v);
      }
    }
    self.spread = self.spread.max(max - min);
  }

  // Only discard a site if both this and its shared profile remain
  // concentrated on the same letter even after any two factors are removed.
  fn certain(&self, index: usize) -> bool {
    let limit = (FOLD_FLOOR * FOLD_RELATIVE_TOL * 0.01).ln();
    self
      .logs
      .iter()
      .enumerate()
      .all(|(i, &p)| i == index || p - self.logs[index] + 2.0 * self.spread < limit)
  }

  fn without<'a>(&self, factors: impl Iterator<Item = &'a [f64]>) -> SiteProfile {
    let mut logs = self.logs.clone();
    let mut zeros = self.zeros.clone();
    for factor in factors {
      for (i, &p) in factor.iter().enumerate() {
        if p <= 0.0 {
          zeros[i] -= 1;
        } else {
          logs[i] -= p.ln();
        }
      }
    }
    for (p, z) in logs.iter_mut().zip(zeros) {
      if z != 0 {
        *p = f64::NEG_INFINITY;
      }
    }
    softmax_with_log_norm_inplace(aview_mut1(&mut logs));
    logs
  }
}

impl Side {
  // An exception is a variable profile or a change of reference at a
  // supported position. If all exceptions leave, the shared row applies.
  fn factor(&self, pos: usize, state: AsciiChar) -> (bool, Option<&[f64]>) {
    if let Some(v) = self.across.variable.get(pos) {
      return (true, Some(v.dis));
    }
    if range_contains(&self.missing, pos) {
      return (false, None);
    }
    let label = self
      .key
      .binary_search_by_key(&pos, |c| c.0)
      .map_or(state, |i| self.key[i].1);
    (label != state, self.across.fixed.get(label).map(|v| v.dis.as_slice()))
  }
}

struct Row {
  pos: usize,
  state: AsciiChar,
  exceptions: usize,
  product: Product,
}

pub(super) struct Full {
  fixed: Vec<(AsciiChar, Product)>,
  rows: Vec<Row>,
  sparse: Vec<((usize, usize), SmallVec<[Edge; 2]>)>,
}

impl Full {
  pub(super) fn new(frame: &ProfileFrame<'_>, alphabet: &Alphabet, sides: &[(Edge, &Side)]) -> Self {
    let mut fixed = Vec::new();
    for state in alphabet.canonical() {
      let mut product = Product::new(alphabet.n_canonical());
      for (_, side) in sides {
        product.add(&side.across.fixed[state].dis);
      }
      fixed.push((state, product));
    }
    let mut points = BTreeSet::new();
    for (_, side) in sides {
      points.extend(side.across.variable.keys().copied());
      points.extend(side.key.iter().map(|c| c.0));
    }
    let ranges = points.into_iter().map(|pos| (pos, pos + 1)).collect::<Vec<_>>();
    let mut rows = Vec::new();
    for (pos, state) in frame.sites(&ranges) {
      let mut product = Product::new(alphabet.n_canonical());
      let mut exceptions = 0;
      for (_, side) in sides {
        let (exception, factor) = side.factor(pos, state);
        exceptions += usize::from(exception);
        if let Some(factor) = factor {
          product.add(factor);
        }
      }
      if exceptions == 0 {
        continue;
      }
      if let Some(i) = fixed.iter().position(|(s, _)| *s == state)
        && fixed[i].1.certain(i)
        && product.certain(i)
      {
        continue;
      }
      rows.push(Row {
        pos,
        state,
        exceptions,
        product,
      });
    }
    // A range can lose all support only if at most two inputs cover it.
    let mut present = BTreeSet::new();
    let mut events = Vec::new();
    for &(edge, side) in sides {
      present.insert(edge);
      for &(a, b) in &side.missing {
        events.extend([(a, edge, true), (b, edge, false)]);
      }
    }
    events.sort_unstable();
    let mut sparse = Vec::new();
    let mut start = 0;
    for (end, edge, missing) in events {
      if start < end && present.len() <= 2 {
        sparse.push(((start, end), present.iter().copied().collect()));
      }
      if !missing {
        present.insert(edge);
      } else {
        present.remove(&edge);
      }
      start = end;
    }
    Self { fixed, rows, sparse }
  }

  pub(super) fn without(&self, excluded: &[(Edge, &Side)]) -> (SparseSeqDistribution, Ranges) {
    let mut msg = SparseSeqDistribution::default();
    // The conditional screen reads only vectors. It counts sites at the split.
    for (state, product) in &self.fixed {
      let profile = product.without(
        excluded
          .iter()
          .map(|(_, side)| side.across.fixed[*state].dis.as_slice()),
      );
      msg.fixed.insert(*state, 0, profile);
    }
    for row in &self.rows {
      let mut remaining = row.exceptions;
      let mut factors = SmallVec::<[&[f64]; 2]>::new();
      for (_, side) in excluded {
        let (exception, factor) = side.factor(row.pos, row.state);
        remaining -= usize::from(exception);
        factors.extend(factor);
      }
      if remaining == 0 {
        continue;
      }
      let profile = row.product.without(factors.into_iter());
      if !msg
        .fixed
        .get(row.state)
        .is_some_and(|f| is_close_profile(&profile, &f.dis))
      {
        msg.variable.insert(row.pos, row.state, &profile);
      }
    }
    let mut missing = Ranges::new();
    for &((start, end), ref present) in &self.sparse {
      if present.iter().all(|e| excluded.iter().any(|(edge, _)| e == edge)) {
        if let Some(last) = missing.last_mut()
          && last.1 == start
        {
          last.1 = end;
        } else {
          missing.push((start, end));
        }
      }
    }
    (msg, missing)
  }
}

#[test]
fn test_local_exclusion_recovers_underflow_and_zero_factors() {
  let mut full = Product::new(3);
  let tiny = [1e-250, 1.0, 1.0];
  let zero = [0.0, 0.0, 1.0];
  let other = [0.25, 0.5, 0.25];
  full.add(&other);
  full.add(&tiny);
  full.add(&zero);
  let restored = full.without([tiny.as_slice(), zero.as_slice()].into_iter());
  for (a, b) in restored.iter().zip(other) {
    assert!((a - b).abs() < 1e-12);
  }
  let masked = full.without([tiny.as_slice()].into_iter());
  assert_eq!(masked.as_slice(), &[0.0, 0.0, 1.0]);
  let mut balanced = Product::new(2);
  for _ in 0..500 {
    balanced.add(&[0.01, 0.01]);
  }
  balanced.add(&[0.8, 0.2]);
  let profile = balanced.without(std::iter::empty());
  assert!((profile[0] - 0.8).abs() < 1e-12);
}
