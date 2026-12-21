use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::sparse::INLINE_STATES;
use crate::seq::composition::Composition;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use std::collections::BTreeMap;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, AsciiTable, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;

pub(super) struct ProfilePath {
  root: Seq,
  counts: BlockCounts,
  nodes: NodeMap<ProfileNode>,
  changes: EdgeMap<Vec<Change>>,
}

impl ProfilePath {
  pub(super) fn new(partition: &PartitionMarginalSparse, schedule: &GraphSchedule<'_>) -> Result<Self, Report> {
    let raw = PathStates::new(partition, schedule)?;
    let mut root = partition.root_sequence.clone();
    let mut labels = profile_labels(&raw, schedule, &mut root)?;
    let mut path = Self {
      counts: BlockCounts::new(&root, &partition.alphabet),
      root,
      nodes: NodeMap::new(),
      changes: EdgeMap::new(),
    };
    for &key in schedule.preorder() {
      if !partition.obs_nodes.contains_key(key) {
        continue;
      }
      let parent = raw.parents.get(key).copied();
      let composition = if let Some((above, edge)) = parent {
        let mut changes = raw
          .subs(edge)
          .iter()
          .map(|sub| (sub.pos(), sub.reff(), sub.qry()))
          .collect::<Vec<_>>();
        if let Some(states) = labels.remove(key) {
          let ranges = states.keys().map(|&pos| (pos, pos + 1)).collect::<Vec<_>>();
          for (pos, from) in path.frame(above).sites(&ranges) {
            let to = states[&pos];
            if to != from {
              changes.push((pos, from, to));
            }
          }
          changes.sort_unstable_by_key(|change| change.0);
        }
        let mut composition = path.nodes[&above].composition.clone();
        for &(_, a, b) in &changes {
          composition.adjust_count(a, -1);
          composition.adjust_count(b, 1);
        }
        path.changes.insert(edge, changes);
        composition
      } else {
        Composition::with_seq(&path.root, &partition.alphabet)
      };
      path.nodes.insert(key, ProfileNode { parent, composition });
    }
    Ok(path)
  }

  pub(super) fn frame(&self, key: GraphNodeKey) -> ProfileFrame<'_> {
    ProfileFrame { path: self, key }
  }

  pub(super) fn changes(&self, edge: GraphEdgeKey) -> &[Change] {
    &self.changes[&edge]
  }
}

pub(super) struct ProfileFrame<'a> {
  path: &'a ProfilePath,
  key: GraphNodeKey,
}

impl ProfileFrame<'_> {
  pub(super) fn composition(&self) -> &Composition {
    &self.path.nodes[&self.key].composition
  }

  pub(super) fn sites(&self, ranges: &[(usize, usize)]) -> Vec<(usize, AsciiChar)> {
    let mut sites = states_at(&self.path.root, ranges);
    self.changes_in(ranges, |index, (_, _, b)| sites[index].1 = b);
    sites
  }

  fn changes_in(&self, ranges: &[(usize, usize)], mut visit: impl FnMut(usize, Change)) {
    let (Some(&(low, _)), Some(&(_, high))) = (ranges.first(), ranges.last()) else {
      return;
    };
    let mut edges = SmallVec::<[&[Change]; 32]>::new();
    let mut key = self.key;
    while let Some((parent, edge)) = self.path.nodes[&key].parent {
      let changes = self.path.changes(edge);
      if let (Some(first), Some(last)) = (changes.first(), changes.last())
        && first.0 < high
        && low <= last.0
      {
        edges.push(changes);
      }
      key = parent;
    }
    for changes in edges.into_iter().rev() {
      let mut offset = 0;
      let mut ranges = ranges.iter().copied().peekable();
      for &change in changes {
        let pos = change.0;
        while let Some((start, end)) = ranges.next_if(|&(_, end)| end <= pos) {
          offset += end - start;
        }
        let Some(&(start, _)) = ranges.peek() else { break };
        if start <= pos {
          visit(offset + pos - start, change);
        }
      }
    }
  }
}

impl NodeSeq for ProfileFrame<'_> {
  fn count_states(
    &self,
    _alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    let blocks = &self.path.counts;
    let mut counts = blocks.count(&self.path.root, ranges, listed);
    self.changes_in(ranges, |_, (pos, a, b)| {
      if listed.binary_search(&pos).is_err() {
        if let Some(n) = counts.get_mut(usize::from(blocks.index[a])) {
          *n -= 1;
        }
        if let Some(n) = counts.get_mut(usize::from(blocks.index[b])) {
          *n += 1;
        }
      }
    });
    counts
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    for (pos, state) in self.sites(ranges) {
      visit(pos, state);
    }
  }
}

pub(super) type Change = (usize, AsciiChar, AsciiChar);

struct ProfileNode {
  parent: Option<(GraphNodeKey, GraphEdgeKey)>,
  composition: Composition,
}

fn profile_labels(
  raw: &PathStates<'_>,
  schedule: &GraphSchedule<'_>,
  root: &mut Seq,
) -> Result<NodeMap<BTreeMap<usize, AsciiChar>>, Report> {
  let partition = raw.partition;
  let mut labels = NodeMap::<BTreeMap<usize, AsciiChar>>::new();
  for &key in schedule.postorder() {
    let Some(obs) = partition.obs_nodes.get(key) else {
      continue;
    };
    let Some(&(above, _)) = raw.parents.get(key) else {
      if let Some(states) = labels.get(key) {
        for (&pos, &state) in states {
          root[pos] = state;
        }
      }
      continue;
    };
    let missing = &partition.obs_nodes[&above].non_char;
    if missing.is_empty() {
      continue;
    }
    let restored = range_difference(missing, &obs.non_char);
    let mut states = labels.remove(key).unwrap_or_default();
    if !restored.is_empty() {
      raw.node(key).for_each_state(&restored, &mut |pos, state| {
        states.insert(pos, state);
      });
    }
    for (&pos, &state) in &states {
      if range_contains(missing, pos) {
        let chosen = labels.entry(above).or_default().entry(pos).or_insert(state);
        if label_rank(&partition.alphabet, state)? < label_rank(&partition.alphabet, *chosen)? {
          *chosen = state;
        }
      }
    }
    if !states.is_empty() {
      labels.insert(key, states);
    }
  }
  Ok(labels)
}

fn label_rank(alphabet: &Alphabet, state: AsciiChar) -> Result<LabelRank, Report> {
  Ok(if alphabet.is_canonical(state) {
    LabelRank::Canonical(alphabet.index(state)?)
  } else if alphabet.is_unknown(state) {
    LabelRank::Unknown
  } else {
    LabelRank::Other(usize::from(state))
  })
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum LabelRank {
  Canonical(usize),
  Other(usize),
  Unknown,
}

impl NodeSeq for Seq {
  fn count_states(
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

pub(crate) fn states_at(sequence: &dyn NodeSeq, ranges: &[(usize, usize)]) -> Vec<(usize, AsciiChar)> {
  let mut states = Vec::with_capacity(ranges.iter().map(|(start, end)| end - start).sum());
  sequence.for_each_state(ranges, &mut |pos, state| states.push((pos, state)));
  states
}

pub(crate) trait NodeSeq {
  fn count_states(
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
    let subs = self.subs(edge);
    subs
      .binary_search_by_key(&pos, Sub::pos)
      .ok()
      .map(|index| EdgeEvent::Sub(&subs[index]))
  }

  fn overrides(&self, mut key: GraphNodeKey, ranges: &[(usize, usize)]) -> Overrides<'_> {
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
      let unknown = &self.partition.obs_nodes[&key].unknown;
      let (low, high) = (remaining[0].0, remaining[remaining.len() - 1].1);
      let overlaps =
        matches!((unknown.first(), unknown.last()), (Some(first), Some(last)) if first.0 < high && low < last.1);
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
          if indel.is_deletion() {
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
    let Overrides { base, remaining, parts } = self.states.overrides(self.key, ranges);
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

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    let Overrides { base, remaining, parts } = self.states.overrides(self.key, ranges);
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
