use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::sparse::INLINE_STATES;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, AsciiTable, Seq};
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::interval::range_union::range_union;

impl NodeSeq for Seq {
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    count_states(alphabet, self, ranges, listed)
  }

  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    count_states(alphabet, self, ranges, listed)
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    for &(start, end) in ranges {
      for pos in start..end {
        visit(pos, self[pos]);
      }
    }
  }
}

pub(crate) trait NodeSeq {
  /// Counts of the canonical states of the node on the ranges, without the listed positions. Unobserved ranges count
  /// as unknown.
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]>;

  /// The same counts, with the states inherited from the ancestors on unobserved ranges.
  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]>;

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar));
}

pub(crate) fn count_states(
  alphabet: &Alphabet,
  sequence: &Seq,
  ranges: &[(usize, usize)],
  listed: &[usize],
) -> SmallVec<[usize; INLINE_STATES]> {
  let mut counts: SmallVec<[usize; INLINE_STATES]> = smallvec![0; alphabet.n_canonical()];
  add_state_counts(alphabet, &mut counts, ranges, listed, |pos| sequence[pos]);
  counts
}

/// How a walk up the tree reads the states of a node.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Reading {
  /// The states of the node, with its unknown ranges as unknown.
  States,
  /// The same, with the states inherited from the ancestors on its unknown ranges.
  Reference,
  /// The same, and on the ranges that a deletion leaves gapped, the states that the deletion removed.
  Ancestral,
}

pub(crate) struct PathStates<'a> {
  partition: &'a PartitionMarginalSparse,
  parents: NodeMap<(GraphNodeKey, GraphEdgeKey)>,
  sorted_subs: EdgeMap<Vec<Sub>>,
  spans: EdgeMap<(usize, usize)>,
  root_counts: NodeMap<BlockCounts>,
}

impl<'a> PathStates<'a> {
  pub(crate) fn new(partition: &'a PartitionMarginalSparse, schedule: &GraphSchedule<'_>) -> Result<Self, Report> {
    let inheritance = &partition.inheritance;
    let mut parents = NodeMap::new();
    let mut sorted_subs = EdgeMap::new();
    let mut spans = EdgeMap::new();
    let mut root_counts = NodeMap::new();
    for &key in schedule.preorder() {
      if !partition.obs_nodes.contains_key(key) {
        continue;
      }
      match inheritance.parent(schedule, key) {
        None => {
          root_counts.insert(key, BlockCounts::new(&partition.root_sequence, &partition.alphabet));
        },
        Some((_, parent, edge)) => {
          if !root_counts.contains_key(parent) && !parents.contains_key(parent) {
            return Err(make_internal_report!(
              "Node {key} has no sequence of its own and its parent {parent} has no state to inherit"
            ));
          }
          let edge_obs = partition
            .obs_edges
            .get(edge)
            .ok_or_else(|| make_internal_report!("Edge {edge} carries sites but has no observation"))?;
          let subs = edge_obs.fitch_subs();
          let starts = subs
            .iter()
            .map(Sub::pos)
            .chain(edge_obs.indels.iter().map(|indel| indel.range.0));
          let ends = subs
            .iter()
            .map(|sub| sub.pos() + 1)
            .chain(edge_obs.indels.iter().map(|indel| indel.range.1));
          if let (Some(start), Some(end)) = (starts.min(), ends.max()) {
            spans.insert(edge, (start, end));
          }
          if !subs.is_sorted_by_key(Sub::pos) {
            let mut subs = subs.to_vec();
            subs.sort_by_key(Sub::pos);
            sorted_subs.insert(edge, subs);
          }
          parents.insert(key, (parent, edge));
        },
      }
    }
    Ok(Self {
      partition,
      parents,
      sorted_subs,
      spans,
      root_counts,
    })
  }

  pub(crate) fn node(&self, key: GraphNodeKey) -> PathSeq<'_, 'a> {
    PathSeq { states: self, key }
  }

  fn subs(&self, edge: GraphEdgeKey) -> &[Sub] {
    self
      .sorted_subs
      .get(edge)
      .map_or_else(|| self.partition.obs_edges[&edge].fitch_subs(), Vec::as_slice)
  }

  pub(crate) fn child_state(&self, edge: GraphEdgeKey, pos: usize, parent_state: AsciiChar) -> AsciiChar {
    match self.edge_event(edge, pos) {
      Some(EdgeEvent::Indel(indel)) if indel.is_deletion() => self.partition.alphabet.gap(),
      Some(EdgeEvent::Indel(indel)) => indel.seq[pos - indel.range.0],
      Some(EdgeEvent::Sub(sub)) => sub.qry(),
      None => parent_state,
    }
  }

  pub(crate) fn parent_state(&self, edge: GraphEdgeKey, pos: usize, child_state: AsciiChar) -> AsciiChar {
    match self.edge_event(edge, pos) {
      Some(EdgeEvent::Indel(indel)) if indel.is_deletion() => indel.seq[pos - indel.range.0],
      Some(EdgeEvent::Indel(_)) => self.partition.alphabet.gap(),
      Some(EdgeEvent::Sub(sub)) => sub.reff(),
      None => child_state,
    }
  }

  /// The positions where the sequence that an insertion on the edge into `child` gains differs from the states of the
  /// parent read through deletions, as `(position, parent state, child state)`: a gap where no ancestor has a state, or
  /// the state that a deletion above removed. Read with one walk over the range of each insertion.
  pub(crate) fn insertion_changes(&self, child: GraphNodeKey) -> Vec<(usize, AsciiChar, AsciiChar)> {
    let Some(&(parent, edge)) = self.parents.get(child) else {
      return vec![];
    };
    let mut changes = vec![];
    for indel in self.partition.obs_edges[&edge]
      .indels
      .iter()
      .filter(|indel| !indel.is_deletion())
    {
      self
        .node(parent)
        .for_each_ancestral_state(&[indel.range], &mut |pos, upper| {
          let lower = indel.seq[pos - indel.range.0];
          if upper != lower {
            changes.push((pos, upper, lower));
          }
        });
    }
    changes.sort_by_key(|&(pos, _, _)| pos);
    changes
  }

  /// The positions where the states of `child` and of its parent differ, read through deletions, as `(position, parent
  /// state, child state)`: the substitutions of the edge and the sequence an insertion on it gains.
  #[cfg_attr(
    not(test),
    expect(dead_code, reason = "the walk of the placement prototype will build it")
  )]
  pub(crate) fn edge_changes(&self, child: GraphNodeKey) -> Vec<(usize, AsciiChar, AsciiChar)> {
    let Some(&(_, edge)) = self.parents.get(child) else {
      return vec![];
    };
    let insertions = self.insertion_changes(child);
    let subs = self
      .subs(edge)
      .iter()
      .filter(|sub| insertions.binary_search_by_key(&sub.pos(), |&(pos, _, _)| pos).is_err())
      .map(|sub| (sub.pos(), sub.reff(), sub.qry()))
      .collect::<Vec<_>>();
    let mut changes = insertions;
    changes.extend(subs);
    changes.sort_by_key(|&(pos, _, _)| pos);
    changes
  }

  fn edge_event(&self, edge: GraphEdgeKey, pos: usize) -> Option<EdgeEvent<'_>> {
    let edge_obs = &self.partition.obs_edges[&edge];
    if let Some(indel) = edge_obs
      .indels
      .iter()
      .rev()
      .find(|indel| indel.range.0 <= pos && pos < indel.range.1)
    {
      return Some(EdgeEvent::Indel(indel));
    }
    Sub::at_position(self.subs(edge), pos).map(EdgeEvent::Sub)
  }

  fn overrides(&self, mut key: GraphNodeKey, ranges: &[(usize, usize)], reading: Reading) -> Overrides<'_> {
    let alphabet = &self.partition.alphabet;
    let disjoint = ranges.iter().all(|(start, end)| start < end) && ranges.is_sorted_by(|a, b| a.1 <= b.0);
    let mut remaining = if disjoint {
      ranges.to_vec()
    } else {
      range_union(&[ranges.to_vec()])
    };
    let mut parts = Vec::new();
    loop {
      if remaining.is_empty() {
        return Overrides {
          base: None,
          remaining,
          parts,
        };
      }
      if self.root_counts.contains_key(key) {
        return Overrides {
          base: Some(key),
          remaining,
          parts,
        };
      }
      let Some(&(parent, edge)) = self.parents.get(key) else {
        parts.extend(
          std::mem::take(&mut remaining)
            .into_iter()
            .map(|range| (range, Part::Fill(alphabet.unknown()))),
        );
        continue;
      };
      let unknown = &self.partition.obs_nodes[&key].ranges.unknown;
      let (low, high) = (remaining[0].0, remaining[remaining.len() - 1].1);
      let overlaps = reading == Reading::States
        && matches!((unknown.first(), unknown.last()), (Some(first), Some(last)) if first.0 < high && low < last.1);
      if overlaps {
        let first = unknown.partition_point(|&(_, end)| end <= low);
        for &range in unknown[first..].iter().take_while(|&&(start, _)| start < high) {
          claim(&mut remaining, &mut parts, range, |_| Part::Fill(alphabet.unknown()));
        }
        if remaining.is_empty() {
          continue;
        }
      }
      let (low, high) = (remaining[0].0, remaining[remaining.len() - 1].1);
      let touches = self
        .spans
        .get(edge)
        .is_some_and(|&(start, end)| start < high && low < end);
      if !touches {
        key = parent;
        continue;
      }
      for indel in self.partition.obs_edges[&edge].indels.iter().rev() {
        claim(&mut remaining, &mut parts, indel.range, |(start, end)| {
          if indel.is_deletion() && reading != Reading::Ancestral {
            Part::Fill(alphabet.gap())
          } else {
            Part::Slice(&indel.seq[start - indel.range.0..end - indel.range.0])
          }
        });
      }
      let subs = self.subs(edge);
      let mut hits = Vec::new();
      for &(start, end) in &remaining {
        let first = subs.partition_point(|sub| sub.pos() < start);
        hits.extend(subs[first..].iter().take_while(|sub| sub.pos() < end));
      }
      if !hits.is_empty() {
        let points = hits.iter().map(|sub| (sub.pos(), sub.pos() + 1)).collect::<Vec<_>>();
        remaining = range_difference(&remaining, &points);
        parts.extend(
          hits
            .into_iter()
            .map(|sub| ((sub.pos(), sub.pos() + 1), Part::Fill(sub.qry()))),
        );
      }
      key = parent;
    }
  }
}

pub(crate) struct PathSeq<'s, 'a> {
  states: &'s PathStates<'a>,
  key: GraphNodeKey,
}

impl NodeSeq for PathSeq<'_, '_> {
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    self.count(alphabet, ranges, listed, Reading::States)
  }

  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    self.count(alphabet, ranges, listed, Reading::Reference)
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    self.for_each(ranges, Reading::States, visit);
  }
}

impl PathSeq<'_, '_> {
  /// Counts of the canonical states of the node on the ranges, without the listed positions, read through deletions:
  /// where a deletion leaves the node gapped, the states that the deletion removed, which are the states that index the
  /// rows of messages there.
  #[cfg_attr(
    not(test),
    expect(dead_code, reason = "the walk of the placement prototype will build it")
  )]
  pub(crate) fn count_ancestral_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    self.count(alphabet, ranges, listed, Reading::Ancestral)
  }

  /// The parts of the ranges where the node has no canonical state even read through deletions: sequence that an
  /// insertion below gained, and unknown ancestral states.
  #[cfg_attr(
    not(test),
    expect(dead_code, reason = "the walk of the placement prototype will build it")
  )]
  pub(crate) fn ancestral_gaps(&self, ranges: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let alphabet = &self.states.partition.alphabet;
    let Overrides { base, remaining, parts } = self.states.overrides(self.key, ranges, Reading::Ancestral);
    let mut gaps = vec![];
    // The sequence of an indel is a stretch of states; only a filled stretch can lack one.
    for ((start, end), part) in parts {
      if let Part::Fill(state) = part
        && !alphabet.is_canonical(state)
      {
        gaps.push((start, end));
      }
    }
    match base {
      Some(base) => gaps.extend(range_intersection(&[
        remaining,
        self.states.partition.obs_nodes[&base].ranges.non_char.clone(),
      ])),
      None => gaps.extend(remaining),
    }
    range_union(&[gaps])
  }

  fn count(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
    reading: Reading,
  ) -> SmallVec<[usize; INLINE_STATES]> {
    let Overrides { base, remaining, parts } = self.states.overrides(self.key, ranges, reading);
    let states = self.states;
    let mut counts = match base {
      None => smallvec![0; alphabet.n_canonical()],
      Some(base) => states.root_counts[&base].count(&states.partition.root_sequence, &remaining, listed),
    };
    for ((start, end), part) in parts {
      if let Part::Fill(state) = &part
        && !alphabet.is_canonical(*state)
      {
        continue;
      }
      add_state_counts(alphabet, &mut counts, &[(start, end)], listed, |pos| {
        part.state(pos - start)
      });
    }
    counts
  }

  /// The states of the node on the ranges, read through deletions, as `fn count_ancestral_states()` counts them.
  pub(crate) fn for_each_ancestral_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    self.for_each(ranges, Reading::Ancestral, visit);
  }

  fn for_each(&self, ranges: &[(usize, usize)], reading: Reading, visit: &mut dyn FnMut(usize, AsciiChar)) {
    let Overrides { base, remaining, parts } = self.states.overrides(self.key, ranges, reading);
    let mut pieces = parts
      .into_iter()
      .map(|(range, part)| (range, Some(part)))
      .chain(remaining.into_iter().map(|range| (range, None)))
      .collect::<Vec<_>>();
    pieces.sort_unstable_by_key(|&((start, _), _)| start);
    let base = base.map(|_| &self.states.partition.root_sequence);
    for ((start, end), part) in pieces {
      for pos in start..end {
        let state = match (&part, base) {
          (Some(part), _) => part.state(pos - start),
          (None, Some(base)) => base[pos],
          (None, None) => self.states.partition.alphabet.unknown(),
        };
        visit(pos, state);
      }
    }
  }
}

fn add_state_counts(
  alphabet: &Alphabet,
  counts: &mut [usize],
  ranges: &[(usize, usize)],
  listed: &[usize],
  state_at: impl Fn(usize) -> AsciiChar,
) {
  let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
  for &(start, end) in ranges {
    let first_listed = listed.partition_point(|&pos| pos < start);
    let mut listed = listed[first_listed..]
      .iter()
      .copied()
      .take_while(|&pos| pos < end)
      .peekable();
    for pos in start..end {
      if listed.next_if_eq(&pos).is_some() {
        continue;
      }
      if let Some(index) = canonical.iter().position(|&state| state == state_at(pos)) {
        counts[index] += 1;
      }
    }
  }
}

enum EdgeEvent<'s> {
  Indel(&'s InDel),
  Sub(&'s Sub),
}

struct Overrides<'s> {
  base: Option<GraphNodeKey>,
  remaining: Vec<(usize, usize)>,
  parts: Vec<((usize, usize), Part<'s>)>,
}

fn claim<'s>(
  remaining: &mut Vec<(usize, usize)>,
  parts: &mut Vec<((usize, usize), Part<'s>)>,
  (start, end): (usize, usize),
  part: impl Fn((usize, usize)) -> Part<'s>,
) {
  let first = remaining.partition_point(|&(_, remaining_end)| remaining_end <= start);
  let hits = remaining[first..]
    .iter()
    .take_while(|&&(remaining_start, _)| remaining_start < end)
    .map(|&(remaining_start, remaining_end)| (remaining_start.max(start), remaining_end.min(end)))
    .collect::<Vec<_>>();
  if hits.is_empty() {
    return;
  }
  *remaining = range_difference(remaining, &hits);
  parts.extend(hits.into_iter().map(|hit| (hit, part(hit))));
}

enum Part<'s> {
  Fill(AsciiChar),
  Slice(&'s [AsciiChar]),
}

impl Part<'_> {
  fn state(&self, offset: usize) -> AsciiChar {
    match self {
      Part::Fill(state) => *state,
      Part::Slice(states) => states[offset],
    }
  }
}

struct BlockCounts {
  n_states: usize,
  index: AsciiTable<u8>,
  cumulative: Vec<usize>,
}

impl BlockCounts {
  const BLOCK: usize = 64;

  fn new(sequence: &Seq, alphabet: &Alphabet) -> Self {
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    let n_states = canonical.len();
    let index = AsciiTable::from_fn(|c| {
      canonical
        .iter()
        .position(|&state| state == c)
        .and_then(|index| u8::try_from(index).ok())
        .unwrap_or(u8::MAX)
    });
    let mut cumulative = vec![0_usize; n_states];
    let mut running = vec![0_usize; n_states];
    for block in sequence.as_slice().chunks(Self::BLOCK) {
      for &c in block {
        if let Some(count) = running.get_mut(usize::from(index[c])) {
          *count += 1;
        }
      }
      cumulative.extend_from_slice(&running);
    }
    Self {
      n_states,
      index,
      cumulative,
    }
  }

  fn count(&self, sequence: &Seq, ranges: &[(usize, usize)], listed: &[usize]) -> SmallVec<[usize; INLINE_STATES]> {
    let n = self.n_states;
    let mut counts: SmallVec<[usize; INLINE_STATES]> = smallvec![0; n];
    let scan = |start: usize, end: usize, counts: &mut SmallVec<[usize; INLINE_STATES]>| {
      for &c in &sequence.as_slice()[start..end] {
        if let Some(count) = counts.get_mut(usize::from(self.index[c])) {
          *count += 1;
        }
      }
    };
    for &(start, end) in ranges {
      let first_block = start.div_ceil(Self::BLOCK);
      let last_block = end.div_euclid(Self::BLOCK);
      if first_block >= last_block {
        scan(start, end, &mut counts);
        continue;
      }
      scan(start, first_block * Self::BLOCK, &mut counts);
      scan(last_block * Self::BLOCK, end, &mut counts);
      let (low, high) = (first_block * n, last_block * n);
      for (count, (&below, &above)) in counts.iter_mut().zip(
        self.cumulative[low..low + n]
          .iter()
          .zip(&self.cumulative[high..high + n]),
      ) {
        *count += above - below;
      }
    }
    for &(start, end) in ranges {
      let first = listed.partition_point(|&pos| pos < start);
      for &pos in listed[first..].iter().take_while(|&&pos| pos < end) {
        if let Some(count) = counts.get_mut(usize::from(self.index[sequence[pos]])) {
          *count -= 1;
        }
      }
    }
    counts
  }
}
