//! The Fitch states of the nodes of a sparse partition, read from the explicit sequences (the root's, and those leaves
//! keep) and the edge events on the path to them, without a sequence per node

use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::sparse::message::count_states;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::sparse::{INLINE_STATES, SparseNodeState};
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, AsciiTable, Seq};
use treetime_utils::cast::u32_to_usize;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;

/// The sequence of one node: its state counts over ranges, and its states over ranges
pub(crate) trait NodeSeq {
  /// Number of sites of each canonical state in the ranges, without the listed sites
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]>;

  /// Call `visit` with every site of the ranges and its state, in increasing order of site
  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar));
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

/// The node states of a partition as the marginal passes read them, along the path to the root: those of
/// `fn fitch_node_sequences()`, except that an internal node is unknown where none of its children has data.
///
/// A node keeps an explicit sequence if it is the root of the partition, or a leaf with a sequence of its own. Any
/// other node takes the sequence of its parent with the Fitch substitutions and then the indels of its edge applied,
/// and its unknown sites set to unknown: outside its gaps, or all of them if it is a leaf, which keeps its observation.
pub(crate) struct PathStates<'a> {
  partition: &'a PartitionMarginalSparse,
  explicit: NodeMap<Arc<Seq>>,
  parents: NodeMap<(GraphNodeKey, GraphEdgeKey)>,
  /// The sites each node without a sequence of its own reads as unknown
  unknown: NodeMap<Vec<(usize, usize)>>,
  /// The Fitch substitutions of the edges whose substitutions are out of order, sorted by site
  sorted_subs: EdgeMap<Vec<Sub>>,
  /// The sites from the first to the last event of each edge with events
  spans: EdgeMap<(usize, usize)>,
  /// Cumulative state counts of the explicit sequences of the roots
  root_counts: NodeMap<BlockCounts>,
}

impl<'a> PathStates<'a> {
  pub(crate) fn new(
    partition: &'a PartitionMarginalSparse,
    schedule: &GraphSchedule<'_>,
    node_states: &NodeMap<SparseNodeState>,
  ) -> Result<Self, Report> {
    let inheritance = &partition.inheritance;
    let mut explicit = NodeMap::new();
    let mut parents = NodeMap::new();
    let mut unknown = NodeMap::new();
    let mut sorted_subs = EdgeMap::new();
    let mut spans = EdgeMap::new();
    let mut root_counts = NodeMap::new();
    for &key in schedule.preorder() {
      let Some(state) = node_states.get(key) else {
        continue;
      };
      match inheritance.parent(schedule, key) {
        None => {
          let sequence = if state.sequence.is_empty() {
            Arc::new(partition.root_sequence.clone())
          } else {
            Arc::clone(&state.sequence)
          };
          root_counts.insert(key, BlockCounts::new(&sequence, &partition.alphabet));
          explicit.insert(key, sequence);
        },
        Some((_, parent, edge)) => {
          let is_leaf = inheritance.children(schedule, key).next().is_none();
          if is_leaf && !state.sequence.is_empty() {
            explicit.insert(key, Arc::clone(&state.sequence));
          } else if !explicit.contains_key(parent) && !parents.contains_key(parent) {
            return Err(make_internal_report!(
              "Node {key} has no sequence of its own and its parent {parent} has no state to inherit"
            ));
          }
          let obs = partition
            .obs_nodes
            .get(key)
            .ok_or_else(|| make_internal_report!("Node {key} has a state but no sequence observation"))?;
          let unknown_sites = if is_leaf {
            obs.unknown.clone()
          } else {
            range_difference(&obs.unknown, &obs.gaps)
          };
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
          unknown.insert(key, unknown_sites);
          parents.insert(key, (parent, edge));
        },
      }
    }
    Ok(Self {
      partition,
      explicit,
      parents,
      unknown,
      sorted_subs,
      spans,
      root_counts,
    })
  }

  /// The sequence of `key` if it keeps one: it is a root or a leaf with a sequence of its own
  pub(crate) fn explicit(&self, key: GraphNodeKey) -> Option<&Arc<Seq>> {
    self.explicit.get(key)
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

  /// The Fitch state of the child of `edge` at `pos`, from that of its parent: the inserted state, a gap where the
  /// edge deletes, the query of a substitution, or else the parent's state
  pub(crate) fn child_state(&self, edge: GraphEdgeKey, pos: usize, parent_state: AsciiChar) -> AsciiChar {
    match self.edge_event(edge, pos) {
      Some(EdgeEvent::Indel(indel)) if indel.is_deletion() => self.partition.alphabet.gap(),
      Some(EdgeEvent::Indel(indel)) => indel.seq[pos - indel.range.0],
      Some(EdgeEvent::Sub(sub)) => sub.qry(),
      None => parent_state,
    }
  }

  /// The Fitch state of the parent of `edge` at `pos`, from that of its child: the deleted state, a gap where the edge
  /// inserts, the reference of a substitution, or else the child's state
  pub(crate) fn parent_state(&self, edge: GraphEdgeKey, pos: usize, child_state: AsciiChar) -> AsciiChar {
    match self.edge_event(edge, pos) {
      Some(EdgeEvent::Indel(indel)) if indel.is_deletion() => indel.seq[pos - indel.range.0],
      Some(EdgeEvent::Indel(_)) => self.partition.alphabet.gap(),
      Some(EdgeEvent::Sub(sub)) => sub.reff(),
      None => child_state,
    }
  }

  /// The event of `edge` at `pos`: its last indel there, which the indels applied after the substitutions set, or else
  /// its substitution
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

  /// The parts of `ranges` that the path from `key` up to its explicit sequence sets, nearest first, and that
  /// explicit sequence with the parts of `ranges` it gives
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
      if self.explicit.contains_key(key) {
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
      let unknown = &self.unknown[&key];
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

/// One node of `PathStates`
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
      Some(base) => match states.root_counts.get(base) {
        Some(blocks) => blocks.count(&states.explicit[&base], &remaining, listed),
        None => count_states(alphabet, &states.explicit[&base], &remaining, listed),
      },
    };
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    for ((start, end), part) in parts {
      let first = listed.partition_point(|&pos| pos < start);
      let mut listed = listed[first..].iter().copied().take_while(|&pos| pos < end).peekable();
      for pos in start..end {
        if listed.next_if_eq(&pos).is_some() {
          continue;
        }
        if let Some(index) = canonical.iter().position(|&state| state == part.state(pos - start)) {
          counts[index] += 1;
        }
      }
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
    let base = base.map(|base| &self.states.explicit[&base]);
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

enum EdgeEvent<'s> {
  Indel(&'s InDel),
  Sub(&'s Sub),
}

struct Overrides<'s> {
  /// The node whose explicit sequence gives the remaining sites
  base: Option<GraphNodeKey>,
  remaining: Vec<(usize, usize)>,
  parts: Vec<((usize, usize), Part<'s>)>,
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

/// Move the parts of `remaining` that `range` covers to `parts`, with the states `part` gives them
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

/// Cumulative counts of the canonical states of a sequence at every `BLOCK`-th site, so that a count over a range
/// scans at most two partial blocks
struct BlockCounts {
  n_states: usize,
  /// The index of each canonical state, and `u8::MAX` for any other character
  index: AsciiTable<u8>,
  /// The counts of each state before every block boundary, `n_states` per boundary
  cumulative: Vec<u32>,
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
    let mut cumulative = vec![0_u32; n_states];
    let mut running = vec![0_u32; n_states];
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

  /// Number of sites of each canonical state of `sequence` in the ranges, without the listed sites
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
        *count += u32_to_usize(above - below);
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
