use itertools::Itertools;
use treetime_primitives::AsciiChar;

// A substitution gives the reference on both sides. Explicit rows
// supply a fallback only when no substitution names this position.
#[derive(Clone, Copy, Debug)]
pub(super) struct Candidate {
  pub(super) pos: usize,
  pub(super) state: AsciiChar,
  pub(super) input: usize,
  pub(super) reference: Option<AsciiChar>,
}

impl Candidate {
  pub(super) fn explicit(pos: usize, state: AsciiChar, input: usize) -> Self {
    Self {
      pos,
      state,
      input,
      reference: None,
    }
  }

  pub(super) fn substitution(pos: usize, state: AsciiChar, input: usize, reference: AsciiChar) -> Self {
    Self {
      pos,
      state,
      input,
      reference: Some(reference),
    }
  }
}

#[derive(Clone, Debug)]
pub(crate) struct CandidateSites {
  sites: Vec<(usize, AsciiChar)>,
  references: Vec<Option<AsciiChar>>,
  n_messages: usize,
}

impl CandidateSites {
  pub(super) fn from_sorted(n_messages: usize, events: impl Iterator<Item = Candidate>) -> Self {
    let capacity = events.size_hint().1.unwrap_or(0);
    Self::collect_sorted(n_messages, events, capacity)
  }

  fn collect_sorted(n_messages: usize, events: impl Iterator<Item = Candidate>, capacity: usize) -> Self {
    let mut sites: Vec<(usize, AsciiChar)> = Vec::with_capacity(capacity);
    let mut references = Vec::with_capacity(capacity * n_messages);
    for event in events {
      if let Some((pos, state)) = sites.last_mut()
        && *pos == event.pos
      {
        if event.reference.is_some() {
          *state = event.state;
        }
      } else {
        debug_assert!(sites.last().is_none_or(|&(pos, _)| pos < event.pos));
        sites.push((event.pos, event.state));
        references.resize(references.len() + n_messages, None);
      }
      if let Some(reference) = event.reference {
        let offset = references.len() - n_messages;
        references[offset + event.input] = Some(reference);
      }
    }
    Self {
      sites,
      references,
      n_messages,
    }
  }

  pub(super) fn from_children<S, V>(inputs: impl ExactSizeIterator<Item = (S, V)> + Clone) -> Self
  where
    S: Iterator<Item = Candidate>,
    V: Iterator<Item = Candidate>,
  {
    let n = inputs.len();
    let before = |a: &Candidate, b: &Candidate| a.pos <= b.pos;
    if n <= 2 {
      let mut streams = inputs.map(|(subs, rows)| subs.merge_by(rows, before));
      let Some(left) = streams.next() else {
        return Self::from_sorted(0, std::iter::empty());
      };
      return match streams.next() {
        None => Self::from_sorted(n, left),
        Some(right) => Self::from_sorted(n, left.merge_by(right, before)),
      };
    }
    // Wide polytomies favor a stable sort over a heap merge. Reserve
    // reference rows by distinct position to bound memory on collisions.
    let capacity = inputs
      .clone()
      .map(|(s, v)| s.size_hint().1.unwrap_or(0) + v.size_hint().1.unwrap_or(0))
      .sum();
    let mut events = Vec::with_capacity(capacity);
    for (subs, rows) in inputs {
      events.extend(subs);
      events.extend(rows);
    }
    events.sort_by_key(|event| event.pos);
    let unique = events.chunk_by(|a, b| a.pos == b.pos).count();
    Self::collect_sorted(n, events.into_iter(), unique)
  }

  pub(crate) fn len(&self) -> usize {
    self.sites.len()
  }

  pub(crate) fn iter(&self) -> impl Iterator<Item = (usize, AsciiChar, &[Option<AsciiChar>])> {
    let n = self.n_messages;
    self
      .sites
      .iter()
      .enumerate()
      .map(move |(index, &(pos, state))| (pos, state, &self.references[index * n..(index + 1) * n]))
  }

  pub(super) fn in_range(&self, start: usize, end: usize) -> impl Iterator<Item = AsciiChar> + '_ {
    let first = self.sites.partition_point(|&(pos, _)| pos < start);
    self.sites[first..]
      .iter()
      .take_while(move |&&(pos, _)| pos < end)
      .map(|&(_, state)| state)
  }

  pub(crate) fn fill_missing_references(&mut self, fill: impl Fn(usize, usize, AsciiChar) -> AsciiChar) {
    let n = self.n_messages;
    for (index, &(pos, state)) in self.sites.iter().enumerate() {
      for (message, reference) in self.references[index * n..(index + 1) * n].iter_mut().enumerate() {
        if reference.is_none() {
          *reference = Some(fill(message, pos, state));
        }
      }
    }
  }
}
