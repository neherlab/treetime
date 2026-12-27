#[cfg(test)]
use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
#[cfg(test)]
use crate::partition::storage::sparse::INLINE_STATES;
use crate::seq::mutation::Sub;
use eyre::Report;
#[cfg(test)]
use smallvec::SmallVec;
#[cfg(test)]
use smallvec::smallvec;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;

impl NodeSeq for Seq {
  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    for &(start, end) in ranges {
      for pos in start..end {
        visit(pos, self[pos]);
      }
    }
  }
}

pub(crate) trait NodeSeq {
  #[cfg(test)]
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    let mut counts = smallvec![0;alphabet.n_canonical()];
    self.for_each_state(ranges, &mut |pos, state| {
      if listed.binary_search(&pos).is_err()
        && let Some(index) = alphabet.canonical().position(|c| c == state)
      {
        counts[index] += 1;
      }
    });
    counts
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar));
}

#[cfg(test)]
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

pub(super) struct PathStates<'a> {
  partition: &'a PartitionMarginalSparse,
  parents: NodeMap<(GraphNodeKey, GraphEdgeKey)>,
  sorted_subs: EdgeMap<Vec<Sub>>,
  spans: EdgeMap<(usize, usize)>,
  roots: NodeMap<()>,
}

impl<'a> PathStates<'a> {
  pub(super) fn new(partition: &'a PartitionMarginalSparse, schedule: &GraphSchedule<'_>) -> Result<Self, Report> {
    let inheritance = &partition.inheritance;
    let mut parents = NodeMap::new();
    let mut sorted_subs = EdgeMap::new();
    let mut spans = EdgeMap::new();
    let mut roots = NodeMap::new();
    for &key in schedule.preorder() {
      if !partition.obs_nodes.contains_key(key) {
        continue;
      }
      match inheritance.parent(schedule, key) {
        None => {
          roots.insert(key, ());
        },
        Some((_, parent, edge)) => {
          if !roots.contains_key(parent) && !parents.contains_key(parent) {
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
      roots,
    })
  }

  pub(super) fn node(&self, key: GraphNodeKey) -> PathSeq<'_, 'a> {
    PathSeq {
      states: self,
      key,
      raw: false,
    }
  }

  // Reference replay for a virtual prune that uncovers a masked ancestor.
  #[cfg(test)]
  pub(super) fn raw_node(&self, key: GraphNodeKey) -> PathSeq<'_, 'a> {
    PathSeq {
      states: self,
      key,
      raw: true,
    }
  }

  pub(super) fn subs(&self, edge: GraphEdgeKey) -> &[Sub] {
    self
      .sorted_subs
      .get(edge)
      .map_or_else(|| self.partition.obs_edges[&edge].fitch_subs(), Vec::as_slice)
  }

  fn overrides(&self, mut key: GraphNodeKey, ranges: &[(usize, usize)], raw: bool) -> Overrides<'_> {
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
      if self.roots.contains_key(key) {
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
      let overlaps =
        matches!((unknown.first(), unknown.last()), (Some(first), Some(last)) if first.0 < high && low < last.1);
      if !raw && overlaps {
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

pub(super) struct PathSeq<'s, 'a> {
  raw: bool,
  states: &'s PathStates<'a>,
  key: GraphNodeKey,
}

impl NodeSeq for PathSeq<'_, '_> {
  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    let Overrides { base, remaining, parts } = self.states.overrides(self.key, ranges, self.raw);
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

#[cfg(test)]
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
