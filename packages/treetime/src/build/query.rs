use crate::alphabet::alphabet::Alphabet;
use itertools::{EitherOrBoth, Itertools, izip};
use std::mem;
use treetime_primitives::{AsciiChar, Seq, StateSet};
use treetime_utils::interval::range::range_contains;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Query {
  diffs: Vec<(usize, StateSet)>,
  missing: Vec<(usize, usize)>,
  gaps: Vec<(usize, usize)>,
}

impl Query {
  pub(crate) fn from_seq(seq: &Seq, reference: &Seq, alphabet: &Alphabet) -> Self {
    let mut diffs = Vec::new();
    let mut missing = Vec::new();
    let mut gaps = Vec::new();
    let mut missing_start: Option<usize> = None;
    let mut gap_start: Option<usize> = None;
    for (pos, (&state, &reff)) in izip!(seq.as_slice(), reference.as_slice()).enumerate() {
      if state == reff && alphabet.is_canonical(state) {
        if let Some(start) = missing_start.take() {
          missing.push((start, pos));
        }
        if let Some(start) = gap_start.take() {
          gaps.push((start, pos));
        }
        continue;
      }
      let obs = observed_states(state, alphabet);
      if state != reff
        && let Some(states) = obs
      {
        diffs.push((pos, states));
      }
      if obs.is_none() {
        missing_start.get_or_insert(pos);
      } else if let Some(start) = missing_start.take() {
        missing.push((start, pos));
      }
      if alphabet.is_gap(state) {
        gap_start.get_or_insert(pos);
      } else if let Some(start) = gap_start.take() {
        gaps.push((start, pos));
      }
    }
    for (offset, &state) in seq.as_slice().iter().skip(reference.len()).enumerate() {
      let pos = reference.len() + offset;
      let obs = observed_states(state, alphabet);
      if obs.is_none() {
        missing_start.get_or_insert(pos);
      } else if let Some(start) = missing_start.take() {
        missing.push((start, pos));
      }
      if alphabet.is_gap(state) {
        gap_start.get_or_insert(pos);
      } else if let Some(start) = gap_start.take() {
        gaps.push((start, pos));
      }
    }
    let len = seq.len();
    if let Some(start) = missing_start {
      missing.push((start, len));
    }
    if let Some(start) = gap_start {
      gaps.push((start, len));
    }
    Self { diffs, missing, gaps }
  }

  pub(crate) fn rebase(&mut self, from: &Seq, to: &Seq, changed: &[usize]) {
    let changed = changed
      .iter()
      .copied()
      .filter(|&pos| from[pos] != to[pos] && !self.is_missing(pos))
      .collect_vec();
    if changed.is_empty() {
      return;
    }
    self.diffs = mem::take(&mut self.diffs)
      .into_iter()
      .merge_join_by(changed, |&(pos, _), &changed| pos.cmp(&changed))
      .filter_map(|entry| match entry {
        EitherOrBoth::Left(diff) => Some(diff),
        EitherOrBoth::Both((pos, states), _) => (states != StateSet::from_char(to[pos])).then_some((pos, states)),
        EitherOrBoth::Right(pos) => Some((pos, StateSet::from_char(from[pos]))),
      })
      .collect();
  }

  pub(crate) fn from_state_and_sets(state: &[(usize, AsciiChar)], sets: &[(usize, StateSet)], reference: &Seq) -> Self {
    let diffs = state
      .iter()
      .map(|&(pos, value)| (pos, StateSet::from_char(value)))
      .merge_join_by(sets, |a, b| a.0.cmp(&b.0))
      .map(|entry| match entry {
        EitherOrBoth::Left(single) => single,
        EitherOrBoth::Right(&set) | EitherOrBoth::Both(_, &set) => set,
      })
      .filter(|&(pos, set)| !(set.len() == 1 && set.contains(reference[pos])))
      .collect();
    Self {
      diffs,
      missing: vec![],
      gaps: vec![],
    }
  }

  #[inline]
  pub(crate) fn is_missing(&self, pos: usize) -> bool {
    !self.missing.is_empty() && range_contains(&self.missing, pos)
  }

  #[cfg_attr(
    dylint_lib = "custom",
    expect(
      error_dropped_by_pattern,
      reason = "a search miss gives an insertion index, and the reference supplies the state"
    )
  )]
  #[inline]
  pub(crate) fn states(&self, pos: usize, reference: &Seq) -> Option<StateSet> {
    if let Ok(index) = self.diffs.binary_search_by_key(&pos, |&(p, _)| p) {
      return Some(self.diffs[index].1);
    }
    (!self.is_missing(pos)).then(|| StateSet::from_char(reference[pos]))
  }

  pub(crate) fn entries(&self) -> &[(usize, StateSet)] {
    &self.diffs
  }

  pub(crate) fn missing(&self) -> &[(usize, usize)] {
    &self.missing
  }

  pub(crate) fn gaps(&self) -> &[(usize, usize)] {
    &self.gaps
  }

  pub(crate) fn n_missing(&self) -> usize {
    self.missing.iter().map(|(start, end)| end - start).sum()
  }

  pub(crate) fn n_missing_in_either(&self, other: &Self) -> usize {
    let mut shared = 0;
    let (mut own, mut theirs) = (self.missing.iter().peekable(), other.missing.iter().peekable());
    while let (Some(&&(own_start, own_end)), Some(&&(their_start, their_end))) = (own.peek(), theirs.peek()) {
      shared += own_end.min(their_end).saturating_sub(own_start.max(their_start));
      if own_end <= their_end {
        own.next();
      } else {
        theirs.next();
      }
    }
    self.n_missing() + other.n_missing() - shared
  }

  #[cfg(test)]
  pub(crate) fn root_cost(&self, reference: &Seq) -> usize {
    self
      .diffs
      .iter()
      .filter(|&&(pos, states)| !states.contains(reference[pos]))
      .count()
  }

  pub(crate) fn distance(&self, other: &Self, reference: &Seq) -> usize {
    let single = |pos: usize| StateSet::from_char(reference[pos]);
    self
      .diffs
      .iter()
      .merge_join_by(&other.diffs, |a, b| a.0.cmp(&b.0))
      .filter(|entry| {
        let (own, theirs) = match *entry {
          EitherOrBoth::Both(&(_, own), &(_, theirs)) => (own, theirs),
          EitherOrBoth::Left(&(pos, own)) => {
            if other.is_missing(pos) {
              return false;
            }
            (own, single(pos))
          },
          EitherOrBoth::Right(&(pos, theirs)) => {
            if self.is_missing(pos) {
              return false;
            }
            (single(pos), theirs)
          },
        };
        own.intersection(&theirs).is_empty()
      })
      .count()
  }
}

pub(crate) fn observed_states(state: AsciiChar, alphabet: &Alphabet) -> Option<StateSet> {
  (!alphabet.is_unknown(state) && !alphabet.is_gap(state))
    .then(|| alphabet.canonical_states_for(state))
    .flatten()
    .filter(|states| !states.is_empty())
}
