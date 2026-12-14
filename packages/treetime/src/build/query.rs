use crate::alphabet::alphabet::Alphabet;
use crate::seq::find_char_ranges::find_letter_ranges_by;
use itertools::{EitherOrBoth, Itertools, izip};
use std::mem;
use treetime_primitives::{AsciiChar, Seq, StateSet};

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Query {
  diffs: Vec<(usize, StateSet)>,
  missing: Vec<(usize, usize)>,
  /// The gaps among the missing ranges. The search treats them as unknown; the indel reconstruction reads them.
  gaps: Vec<(usize, usize)>,
}

impl Query {
  pub(crate) fn from_seq(seq: &Seq, reference: &Seq, alphabet: &Alphabet) -> Self {
    let diffs = izip!(seq.as_slice(), reference.as_slice())
      .enumerate()
      .filter(|&(_, (&state, &reff))| state != reff)
      .filter_map(|(pos, (&state, _))| Some((pos, observed_states(state, alphabet)?)))
      .collect_vec();
    let missing = find_letter_ranges_by(seq, |state| observed_states(state, alphabet).is_none());
    let gaps = find_letter_ranges_by(seq, |state| alphabet.is_gap(state));
    Self { diffs, missing, gaps }
  }

  /// Number of sites of `seq` that carry no state: unknown, gaps, and characters without a canonical state
  pub(crate) fn count_missing(seq: &Seq, alphabet: &Alphabet) -> usize {
    seq
      .iter()
      .filter(|&&state| observed_states(state, alphabet).is_none())
      .count()
  }

  /// Re-encode the query against `to` instead of `from`, two references that differ at most at `changed`, sorted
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

  pub(crate) fn is_missing(&self, pos: usize) -> bool {
    let index = self.missing.partition_point(|&(_, end)| end <= pos);
    self.missing.get(index).is_some_and(|&(start, _)| start <= pos)
  }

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

/// The canonical states of an observed character, or none for an unknown or gap character or one without a canonical
/// state
pub(crate) fn observed_states(state: AsciiChar, alphabet: &Alphabet) -> Option<StateSet> {
  (!alphabet.is_unknown(state) && !alphabet.is_gap(state))
    .then(|| alphabet.canonical_states(state).ok())
    .flatten()
    .filter(|states| !states.is_empty())
}
