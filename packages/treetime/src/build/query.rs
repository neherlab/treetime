use crate::alphabet::alphabet::Alphabet;
use crate::seq::find_char_ranges::find_letter_ranges_by;
use itertools::{EitherOrBoth, Itertools, izip};
use treetime_primitives::{AsciiChar, Seq, StateSet};

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Query {
  diffs: Vec<(usize, StateSet)>,
  missing: Vec<(usize, usize)>,
}

impl Query {
  pub(crate) fn from_seq(seq: &Seq, reference: &Seq, alphabet: &Alphabet) -> Self {
    let states = |state: AsciiChar| {
      (!alphabet.is_unknown(state) && !alphabet.is_gap(state))
        .then(|| alphabet.canonical_states(state).ok())
        .flatten()
        .filter(|states| !states.is_empty())
    };
    let diffs = izip!(seq.as_slice(), reference.as_slice())
      .enumerate()
      .filter(|&(_, (&state, &reff))| state != reff)
      .filter_map(|(pos, (&state, _))| Some((pos, states(state)?)))
      .collect_vec();
    let missing = find_letter_ranges_by(seq, |state| states(state).is_none());
    Self { diffs, missing }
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
    Self { diffs, missing: vec![] }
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
