//! The Fitch states of the nodes of a sparse partition, read from the explicit sequences (the root's, and those leaves
//! keep) and the edge events on the path to them, without a sequence per node

use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::sparse::message::count_states;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::sparse::{INLINE_STATES, SparseNodeState};
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;

/// The sequence of one node: its state at a site, its state counts over ranges, and its states over ranges
pub(crate) trait NodeSeq {
  fn state(&self, pos: usize) -> AsciiChar;

  /// The states at the sites, which increase
  fn states_at(&self, positions: &[usize]) -> Vec<AsciiChar>;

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
  fn state(&self, pos: usize) -> AsciiChar {
    self[pos]
  }

  fn states_at(&self, positions: &[usize]) -> Vec<AsciiChar> {
    positions.iter().map(|&pos| self[pos]).collect()
  }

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

/// The node states of a partition as `fn fitch_node_sequences()` builds them, read along the path to the root.
///
/// A node keeps an explicit sequence if it is the root of the partition, or a leaf with a sequence of its own. Any
/// other node takes the sequence of its parent with the Fitch substitutions and then the indels of its edge applied,
/// and its unknown sites outside its gaps set to unknown.
pub(crate) struct PathStates<'a> {
  partition: &'a PartitionMarginalSparse,
  explicit: NodeMap<Arc<Seq>>,
  parents: NodeMap<(GraphNodeKey, GraphEdgeKey)>,
  unknown: NodeMap<Vec<(usize, usize)>>,
  /// The Fitch substitutions of the edges whose substitutions are out of order, sorted by site
  sorted_subs: EdgeMap<Vec<Sub>>,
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
          let edge_obs = partition
            .obs_edges
            .get(edge)
            .ok_or_else(|| make_internal_report!("Edge {edge} carries sites but has no observation"))?;
          let subs = edge_obs.fitch_subs();
          if !subs.is_sorted_by_key(Sub::pos) {
            let mut subs = subs.to_vec();
            subs.sort_by_key(Sub::pos);
            sorted_subs.insert(edge, subs);
          }
          unknown.insert(key, range_difference(&obs.unknown, &obs.gaps));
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

  /// The state of `key` at `pos` if its own sequence, unknown sites or parent edge set it, and not its parent
  pub(crate) fn own_state(&self, key: GraphNodeKey, pos: usize) -> Option<AsciiChar> {
    let alphabet = &self.partition.alphabet;
    if let Some(sequence) = self.explicit.get(key) {
      return Some(sequence[pos]);
    }
    let Some(&(_, edge)) = self.parents.get(key) else {
      return Some(alphabet.unknown());
    };
    if range_contains(&self.unknown[&key], pos) {
      return Some(alphabet.unknown());
    }
    let edge_obs = &self.partition.obs_edges[&edge];
    if let Some(indel) = edge_obs
      .indels
      .iter()
      .rev()
      .find(|indel| indel.range.0 <= pos && pos < indel.range.1)
    {
      return Some(if indel.is_deletion() {
        alphabet.gap()
      } else {
        indel.seq[pos - indel.range.0]
      });
    }
    let subs = self.subs(edge);
    subs
      .binary_search_by_key(&pos, Sub::pos)
      .ok()
      .map(|index| subs[index].qry())
  }

  fn state(&self, mut key: GraphNodeKey, pos: usize) -> AsciiChar {
    loop {
      if let Some(state) = self.own_state(key, pos) {
        return state;
      }
      key = self.parents[&key].0;
    }
  }

  /// The states of `key` at the increasing sites, with one walk up the path
  fn states_at(&self, mut key: GraphNodeKey, positions: &[usize]) -> Vec<AsciiChar> {
    let alphabet = &self.partition.alphabet;
    let mut states: Vec<Option<AsciiChar>> = vec![None; positions.len()];
    let mut open = (0..positions.len()).collect::<Vec<_>>();
    while !open.is_empty() {
      if let Some(sequence) = self.explicit.get(key) {
        for &index in &open {
          states[index] = Some(sequence[positions[index]]);
        }
        break;
      }
      let Some(&(parent, edge)) = self.parents.get(key) else {
        for &index in &open {
          states[index] = Some(alphabet.unknown());
        }
        break;
      };
      let mut set = |(start, end): (usize, usize), state: &dyn Fn(usize) -> AsciiChar| {
        let first = open.partition_point(|&index| positions[index] < start);
        for &index in open[first..].iter().take_while(|&&index| positions[index] < end) {
          if states[index].is_none() {
            states[index] = Some(state(positions[index]));
          }
        }
      };
      let (low, high) = (positions[open[0]], positions[open[open.len() - 1]] + 1);
      let unknown = &self.unknown[&key];
      let first = unknown.partition_point(|&(_, end)| end <= low);
      for &range in unknown[first..].iter().take_while(|&&(start, _)| start < high) {
        set(range, &|_| alphabet.unknown());
      }
      for indel in self.partition.obs_edges[&edge].indels.iter().rev() {
        if indel.is_deletion() {
          set(indel.range, &|_| alphabet.gap());
        } else {
          set(indel.range, &|pos| indel.seq[pos - indel.range.0]);
        }
      }
      let subs = self.subs(edge);
      let first = subs.partition_point(|sub| sub.pos() < low);
      for sub in subs[first..].iter().take_while(|sub| sub.pos() < high) {
        set((sub.pos(), sub.pos() + 1), &|_| sub.qry());
      }
      open.retain(|&index| states[index].is_none());
      key = parent;
    }
    states
      .into_iter()
      .map(|state| state.unwrap_or_else(|| alphabet.unknown()))
      .collect()
  }

  /// The parts of `ranges` that the path from `key` up to its explicit sequence sets, nearest first, and that
  /// explicit sequence with the parts of `ranges` it gives
  fn overrides(&self, mut key: GraphNodeKey, ranges: &[(usize, usize)]) -> Overrides<'_> {
    let alphabet = &self.partition.alphabet;
    let mut remaining = range_union(&[ranges.to_vec()]);
    let mut parts = Vec::new();
    loop {
      if remaining.is_empty() {
        return Overrides {
          base: None,
          remaining,
          parts,
        };
      }
      if let Some(sequence) = self.explicit.get(key) {
        return Overrides {
          base: Some(sequence),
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
      let first = unknown.partition_point(|&(_, end)| end <= low);
      for &range in unknown[first..].iter().take_while(|&&(start, _)| start < high) {
        claim(&mut remaining, &mut parts, range, |_| Part::Fill(alphabet.unknown()));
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

/// The states of a node at a set of sites, looked up with one walk, and at any other site one by one
pub(crate) struct SiteStates<'s> {
  sequence: &'s dyn NodeSeq,
  positions: Vec<usize>,
  states: Vec<AsciiChar>,
}

impl<'s> SiteStates<'s> {
  /// The states of `sequence` at the increasing `positions`
  pub(crate) fn new(sequence: &'s dyn NodeSeq, positions: Vec<usize>) -> Self {
    let states = sequence.states_at(&positions);
    Self {
      sequence,
      positions,
      states,
    }
  }

  pub(crate) fn state(&self, pos: usize) -> AsciiChar {
    self
      .positions
      .binary_search(&pos)
      .map_or_else(|_| self.sequence.state(pos), |index| self.states[index])
  }
}

/// One node of `PathStates`
pub(crate) struct PathSeq<'s, 'a> {
  states: &'s PathStates<'a>,
  key: GraphNodeKey,
}

impl NodeSeq for PathSeq<'_, '_> {
  fn state(&self, pos: usize) -> AsciiChar {
    self.states.state(self.key, pos)
  }

  fn states_at(&self, positions: &[usize]) -> Vec<AsciiChar> {
    self.states.states_at(self.key, positions)
  }

  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    let Overrides { base, remaining, parts } = self.states.overrides(self.key, ranges);
    let mut counts = base.map_or_else(
      || smallvec![0; alphabet.n_canonical()],
      |base| count_states(alphabet, base, &remaining, listed),
    );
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

struct Overrides<'s> {
  base: Option<&'s Seq>,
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
