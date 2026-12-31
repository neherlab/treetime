use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::composition_index::{CompositionIndex, CompositionMode};
use crate::partition::storage::sparse::INLINE_STATES;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use std::sync::{Arc, OnceLock};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
#[cfg(test)]
use treetime_primitives::AsciiTable;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::interval::range_union::range_union;

impl NodeSeq for Seq {
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    Ok(count_states(alphabet, self, ranges, listed))
  }

  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    Ok(count_states(alphabet, self, ranges, listed))
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    for &(start, end) in ranges {
      for pos in start..end {
        visit(pos, self[pos]);
      }
    }
  }

  fn for_each_point_state(&self, points: &[usize], visit: &mut dyn FnMut(usize, AsciiChar)) {
    for &pos in points {
      visit(pos, self[pos]);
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
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report>;

  /// The same counts, with the states inherited from the ancestors on unobserved ranges.
  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report>;

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar));

  /// Visits every sorted position in `points` with the node's state there.
  fn for_each_point_state(&self, points: &[usize], visit: &mut dyn FnMut(usize, AsciiChar)) {
    let ranges: Vec<(usize, usize)> = points.iter().map(|&pos| (pos, pos + 1)).collect();
    self.for_each_state(&ranges, visit);
  }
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

/// How an edge-edit overrides walk reads the states of a node.
///
/// Production callers only need two overrides modes (all counts and ancestral reads use
/// `CompositionIndex` directly):
/// - `States`: used by `PathSeq::for_each_state` (`reconstruct::shared_map_changes`), which needs
///   literal gap, ambiguity, and unknown characters that the canonical-only index collapses.
/// - `ThroughDeletions`: used by `PathStates::collect_parsimony`, which reads through deletions
///   for parsimony without borrowing descendant insertions.
///
/// `Reference` and `Ancestral` remain test-only for the independent `count_legacy` and replay oracles.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Reading {
  /// The states of the node, with its unknown ranges as unknown and deleted ranges as gap.
  States,
  /// Reads through deletions (returning the deleted sequence) without borrowing descendant insertions.
  ThroughDeletions,
  /// Test-only oracle: inherits ancestor states on unknown ranges while leaving deletions gapped.
  #[cfg(test)]
  Reference,
  /// Test-only oracle: reads through deletions and borrows descendant insertions below a gapped root.
  #[cfg(test)]
  Ancestral,
}

impl Reading {
  const fn deletion_as_gap(self) -> bool {
    match self {
      Self::States => true,
      Self::ThroughDeletions => false,
      #[cfg(test)]
      Self::Reference => true,
      #[cfg(test)]
      Self::Ancestral => false,
    }
  }
}

pub(crate) type InsertionSource = (GraphEdgeKey, usize);

/// Partition-local inheritance topology and deterministic descendant insertion sources shared by `PathStates` and
/// `CompositionIndex`.
pub(crate) struct SparseTreeSources {
  pub(crate) preorder: Vec<GraphNodeKey>,
  pub(crate) roots: Vec<GraphNodeKey>,
  pub(crate) parents: NodeMap<(GraphNodeKey, GraphEdgeKey)>,
  pub(crate) sources: NodeMap<Vec<((usize, usize), InsertionSource)>>,
}

impl SparseTreeSources {
  pub(crate) fn new(partition: &PartitionMarginalSparse, schedule: &GraphSchedule<'_>) -> Result<Self, Report> {
    let inheritance = partition.inheritance();
    let mut preorder = Vec::new();
    let mut roots = Vec::new();
    let mut is_root = NodeMap::new();
    let mut parents = NodeMap::new();
    for &key in schedule.preorder() {
      if !partition.obs_nodes().contains_key(key) {
        continue;
      }
      preorder.push(key);
      match inheritance.parent(schedule, key) {
        None => {
          roots.push(key);
          is_root.insert(key, ());
        },
        Some((_, parent, edge)) => {
          if !is_root.contains_key(parent) && !parents.contains_key(parent) {
            return Err(make_internal_report!(
              "Node {key} has no sequence of its own and its parent {parent} has no state to inherit"
            ));
          }
          if !partition.obs_edges().contains_key(edge) {
            return Err(make_internal_report!("Edge {edge} carries sites but has no observation"));
          }
          parents.insert(key, (parent, edge));
        },
      }
    }
    let sources = collect_sources(partition, schedule, &parents);
    Ok(Self {
      preorder,
      roots,
      parents,
      sources,
    })
  }
}

fn collect_sources(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  parents: &NodeMap<(GraphNodeKey, GraphEdgeKey)>,
) -> NodeMap<Vec<((usize, usize), InsertionSource)>> {
  let mut children: NodeMap<Vec<(GraphEdgeKey, GraphNodeKey)>> = NodeMap::new();
  for (child, &(parent, edge)) in parents {
    children.entry(parent).or_default().push((edge, child));
  }
  let mut sources: NodeMap<Vec<((usize, usize), InsertionSource)>> = NodeMap::new();
  for &key in schedule.preorder().iter().rev() {
    let Some(below) = children.get_mut(key) else {
      continue;
    };
    below.sort_unstable();
    let gaps = &partition.obs_nodes()[&key].ranges.non_char;
    let mut entries: Vec<((usize, usize), InsertionSource)> = vec![];
    let mut covered: Vec<(usize, usize)> = vec![];
    for &(edge, child) in below.iter() {
      let inserted = partition.obs_edges()[&edge]
        .indels
        .iter()
        .enumerate()
        .filter(|(_, indel)| !indel.is_deletion())
        .map(|(index, indel)| (indel.range, (edge, index)));
      let carried = sources
        .get(child)
        .into_iter()
        .flatten()
        .flat_map(|&(range, source)| {
          range_intersection(&[vec![range], gaps.clone()])
            .into_iter()
            .map(move |piece| (piece, source))
        })
        .collect::<Vec<_>>();
      for (range, source) in inserted.chain(carried) {
        let pieces = range_difference(&[range], &covered);
        if pieces.is_empty() {
          continue;
        }
        covered = range_union(&[covered, pieces.clone()]);
        entries.extend(pieces.into_iter().map(|piece| (piece, source)));
      }
    }
    if !entries.is_empty() {
      entries.sort_unstable_by_key(|&((start, _), _)| start);
      sources.insert(key, entries);
    }
  }
  sources
}

type Source = InsertionSource;

type Change = (usize, AsciiChar, AsciiChar);

pub(crate) struct PathStates<'a> {
  partition: &'a PartitionMarginalSparse,
  preorder: Vec<GraphNodeKey>,
  parents: NodeMap<(GraphNodeKey, GraphEdgeKey)>,
  sorted_subs: EdgeMap<Vec<Sub>>,
  spans: EdgeMap<(usize, usize)>,
  roots: NodeMap<()>,
  sources: NodeMap<Vec<((usize, usize), Source)>>,
  #[cfg(test)]
  readable: OnceLock<NodeMap<Arc<[((usize, usize), Source)]>>>,
  gained: EdgeMap<Vec<Change>>,
  changes: EdgeMap<Vec<Change>>,
  parsimony: OnceLock<EdgeMap<Vec<Change>>>,
  composition: Arc<CompositionIndex>,
  full_composition: OnceLock<Result<Arc<CompositionIndex>, String>>,
  #[cfg(test)]
  legacy_root_counts: OnceLock<NodeMap<BlockCounts>>,
}

impl<'a> PathStates<'a> {
  pub(crate) fn new(partition: &'a PartitionMarginalSparse, schedule: &GraphSchedule<'_>) -> Result<Self, Report> {
    let tree = SparseTreeSources::new(partition, schedule)?;
    let composition = partition.composition_index_with_sources(schedule, &tree)?;
    let SparseTreeSources {
      preorder,
      roots: root_keys,
      parents,
      sources,
    } = tree;
    let mut sorted_subs = EdgeMap::new();
    let mut spans = EdgeMap::new();
    let mut roots = NodeMap::new();
    for key in root_keys {
      roots.insert(key, ());
    }
    for &(_, edge) in parents.values() {
      let edge_obs = &partition.obs_edges()[&edge];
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
    }
    let mut states = Self {
      partition,
      preorder,
      parents,
      sorted_subs,
      spans,
      roots,
      sources,
      #[cfg(test)]
      readable: OnceLock::new(),
      gained: EdgeMap::new(),
      changes: EdgeMap::new(),
      parsimony: OnceLock::new(),
      composition,
      full_composition: OnceLock::new(),
      #[cfg(test)]
      legacy_root_counts: OnceLock::new(),
    };
    let (gained, changes) = states.collect_changes();
    states.gained = gained;
    states.changes = changes;
    Ok(states)
  }

  fn full_composition(&self) -> Result<&Arc<CompositionIndex>, Report> {
    let result = self.full_composition.get_or_init(|| {
      let built = CompositionIndex::new_from_sources(
        self.partition,
        &self.preorder,
        &self.parents,
        &self.sources,
        self.composition.topology_fingerprint(),
      )
      .map(Arc::new)
      .map_err(|err| format!("{err:?}"));
      if let Ok(index) = &built {
        self.partition.cache_composition_index(Arc::clone(index));
      }
      built
    });
    result
      .as_ref()
      .map_err(|msg| make_internal_report!("Failed to upgrade composition index to full modes: {msg}"))
  }

  #[cfg(test)]
  fn collect_readable(&self) -> NodeMap<Arc<[((usize, usize), Source)]>> {
    let mut readable: NodeMap<Arc<[((usize, usize), Source)]>> = NodeMap::new();
    if self.sources.is_empty() {
      return readable;
    }
    for &key in &self.preorder {
      let own = self.sources.get(key).map_or(&[][..], Vec::as_slice);
      let inherited = self
        .parents
        .get(key)
        .and_then(|&(parent, _)| readable.get(parent))
        .map(Arc::clone);
      if own.is_empty() {
        if let Some(inherited) = inherited {
          readable.insert(key, inherited);
        }
        continue;
      }
      let above = inherited.as_deref().unwrap_or(&[]);
      let covered = own.iter().map(|&(range, _)| range).collect::<Vec<_>>();
      let mut entries = own.to_vec();
      for &(range, source) in above {
        entries.extend(
          range_difference(&[range], &covered)
            .into_iter()
            .map(|piece| (piece, source)),
        );
      }
      entries.sort_unstable_by_key(|&((start, _), _)| start);
      readable.insert(key, Arc::from(entries));
    }
    readable
  }

  #[cfg(test)]
  fn source_slice(&self, (edge, index): Source, (start, end): (usize, usize)) -> &[AsciiChar] {
    let indel = &self.partition.obs_edges()[&edge].indels[index];
    &indel.seq[start - indel.range.0..end - indel.range.0]
  }

  fn collect_changes(&self) -> (EdgeMap<Vec<Change>>, EdgeMap<Vec<Change>>) {
    let mut gained = EdgeMap::new();
    let mut changes = EdgeMap::new();
    for (child, &(parent, edge)) in &self.parents {
      let mut found: Vec<Change> = vec![];
      let parent_sources = self.sources.get(parent).map_or(&[][..], Vec::as_slice);
      for indel in &self.partition.obs_edges()[&edge].indels {
        if indel.is_deletion() {
          continue;
        }
        self
          .node(parent)
          .for_each_ancestral_state(&[indel.range], &mut |pos, upper| {
            let lower = indel.seq[pos - indel.range.0];
            if upper != lower {
              found.push((pos, upper, lower));
            }
          });
      }
      let mut differing = vec![];
      for &(range, source) in self.sources.get(child).into_iter().flatten() {
        for &(parent_range, parent_source) in parent_sources {
          if parent_source == source {
            continue;
          }
          let start = range.0.max(parent_range.0);
          let end = range.1.min(parent_range.1);
          if start < end {
            differing.push((start, end));
          }
        }
      }
      if !differing.is_empty() {
        let differing = range_union(&[differing]);
        let mut upper = vec![];
        self
          .node(parent)
          .for_each_ancestral_state(&differing, &mut |pos, state| upper.push((pos, state)));
        let mut lower = vec![];
        self
          .node(child)
          .for_each_ancestral_state(&differing, &mut |pos, state| lower.push((pos, state)));
        for (&(pos, up), &(_, low)) in upper.iter().zip(&lower) {
          if up != low {
            found.push((pos, up, low));
          }
        }
      }
      found.sort_by_key(|&(pos, _, _)| pos);
      found.dedup_by_key(|&mut (pos, _, _)| pos);
      let subs = self
        .subs(edge)
        .iter()
        .filter(|sub| found.binary_search_by_key(&sub.pos(), |&(pos, _, _)| pos).is_err())
        .map(|sub| (sub.pos(), sub.reff(), sub.qry()));
      let mut all = found.clone();
      all.extend(subs);
      all.sort_by_key(|&(pos, _, _)| pos);
      if !found.is_empty() {
        gained.insert(edge, found);
      }
      if !all.is_empty() {
        changes.insert(edge, all);
      }
    }
    (gained, changes)
  }

  fn collect_parsimony(&self) -> EdgeMap<Vec<Change>> {
    let mut parsimony = EdgeMap::new();
    for &(parent, edge) in self.parents.values() {
      let mut found: Vec<Change> = vec![];
      for indel in &self.partition.obs_edges()[&edge].indels {
        if indel.is_deletion() {
          continue;
        }
        self
          .node(parent)
          .for_each(&[indel.range], Reading::ThroughDeletions, &mut |pos, upper| {
            let lower = indel.seq[pos - indel.range.0];
            if upper != lower {
              found.push((pos, upper, lower));
            }
          });
      }
      found.sort_by_key(|&(pos, _, _)| pos);
      found.dedup_by_key(|&mut (pos, _, _)| pos);
      let subs = self
        .subs(edge)
        .iter()
        .filter(|sub| found.binary_search_by_key(&sub.pos(), |&(pos, _, _)| pos).is_err())
        .map(|sub| (sub.pos(), sub.reff(), sub.qry()))
        .collect::<Vec<_>>();
      found.extend(subs);
      found.sort_by_key(|&(pos, _, _)| pos);
      if !found.is_empty() {
        parsimony.insert(edge, found);
      }
    }
    parsimony
  }

  pub(crate) fn parsimony_changes(&self, child: GraphNodeKey) -> &[Change] {
    self
      .parents
      .get(child)
      .and_then(|&(_, edge)| self.parsimony.get_or_init(|| self.collect_parsimony()).get(edge))
      .map_or(&[], Vec::as_slice)
  }

  pub(crate) fn likelihood_child_state(&self, edge: GraphEdgeKey, pos: usize, parent_state: AsciiChar) -> AsciiChar {
    self
      .changes
      .get(edge)
      .and_then(|changes| {
        changes
          .binary_search_by_key(&pos, |&(at, _, _)| at)
          .ok()
          .map(|found| changes[found].2)
      })
      .unwrap_or(parent_state)
  }

  pub(crate) fn likelihood_parent_state(&self, edge: GraphEdgeKey, pos: usize, child_state: AsciiChar) -> AsciiChar {
    self
      .changes
      .get(edge)
      .and_then(|changes| {
        changes
          .binary_search_by_key(&pos, |&(at, _, _)| at)
          .ok()
          .map(|found| changes[found].1)
      })
      .unwrap_or(child_state)
  }

  pub(crate) fn node(&self, key: GraphNodeKey) -> PathSeq<'_, 'a> {
    PathSeq { states: self, key }
  }

  fn subs(&self, edge: GraphEdgeKey) -> &[Sub] {
    self
      .sorted_subs
      .get(edge)
      .map_or_else(|| self.partition.obs_edges()[&edge].fitch_subs(), Vec::as_slice)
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

  pub(crate) fn insertion_changes(&self, child: GraphNodeKey) -> &[Change] {
    self
      .parents
      .get(child)
      .and_then(|&(_, edge)| self.gained.get(edge))
      .map_or(&[], Vec::as_slice)
  }

  pub(crate) fn edge_changes(&self, child: GraphNodeKey) -> &[Change] {
    self
      .parents
      .get(child)
      .and_then(|&(_, edge)| self.changes.get(edge))
      .map_or(&[], Vec::as_slice)
  }

  fn edge_event(&self, edge: GraphEdgeKey, pos: usize) -> Option<EdgeEvent<'_>> {
    let edge_obs = &self.partition.obs_edges()[&edge];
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
    let origin = key;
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
        #[cfg(test)]
        if reading == Reading::Ancestral
          && let Some(entries) = self.readable.get_or_init(|| self.collect_readable()).get(origin)
        {
          let mut hits = vec![];
          let mut next = 0;
          for &(start, end) in &remaining {
            next += entries[next..].partition_point(|&((_, entry_end), _)| entry_end <= start);
            for &((entry_start, entry_end), source) in entries[next..].iter().take_while(|&&((s, _), _)| s < end) {
              let piece = (entry_start.max(start), entry_end.min(end));
              hits.push(piece);
              parts.push((piece, Part::Slice(self.source_slice(source, piece))));
            }
          }
          if !hits.is_empty() {
            remaining = range_difference(&remaining, &hits);
          }
        }
        let _ = origin;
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
      let unknown = &self.partition.obs_nodes()[&key].ranges.unknown;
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
      for indel in self.partition.obs_edges()[&edge].indels.iter().rev() {
        claim(&mut remaining, &mut parts, indel.range, |(start, end)| {
          if indel.is_deletion() && reading.deletion_as_gap() {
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

pub(crate) struct ReferenceSeq<'s, 'a>(pub(crate) PathSeq<'s, 'a>);

impl NodeSeq for ReferenceSeq<'_, '_> {
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.count_reference_states(alphabet, ranges, listed)
  }

  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.0.count_ancestral_states(alphabet, ranges, listed)
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    self.0.for_each_ancestral_state(ranges, visit);
  }

  fn for_each_point_state(&self, points: &[usize], visit: &mut dyn FnMut(usize, AsciiChar)) {
    self.0.for_each_ancestral_point(points, visit);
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
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.count(alphabet, ranges, listed, CompositionMode::States)
  }

  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.count(alphabet, ranges, listed, CompositionMode::Reference)
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    self.for_each(ranges, Reading::States, visit);
  }
}

impl PathSeq<'_, '_> {
  /// Counts of the canonical states of the node on the ranges, without the listed positions, read through deletions:
  /// where a deletion leaves the node gapped, the states that the deletion removed, which are the states that index the
  /// rows of messages there.
  pub(crate) fn count_ancestral_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.count(alphabet, ranges, listed, CompositionMode::Ancestral)
  }

  /// The parts of the ranges where the node has no canonical state even read through deletions: sequence that an
  /// insertion below gained, and unknown ancestral states.
  pub(crate) fn ancestral_gaps(&self, ranges: &[(usize, usize)]) -> Vec<(usize, usize)> {
    self.states.composition.ancestral_non_canonical_ranges(self.key, ranges)
  }

  fn count(
    &self,
    _alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
    mode: CompositionMode,
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    let counts = if self.states.composition.supports(self.key, mode) {
      self.states.composition.count_ranges_clamped(self.key, mode, ranges, listed)?
    } else {
      let full = self.states.full_composition()?;
      full.count_ranges_clamped(self.key, mode, ranges, listed)?
    };
    #[cfg(test)]
    record_count_query(self.key, mode, ranges, listed, &counts);
    Ok(counts)
  }

  /// Legacy overrides-walk reader retained only in test builds as an independent oracle and benchmark baseline.
  #[cfg(test)]
  pub(crate) fn count_legacy(
    &self,
    alphabet: &Alphabet,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    let reading = match mode {
      CompositionMode::States => Reading::States,
      CompositionMode::Reference => Reading::Reference,
      CompositionMode::Ancestral => Reading::Ancestral,
    };
    let states = self.states;
    let root_counts = states.legacy_root_counts.get_or_init(|| {
      states
        .roots
        .keys()
        .map(|key| (key, BlockCounts::new(states.partition.root_sequence(), &states.partition.alphabet)))
        .collect()
    });
    let Overrides { base, remaining, parts } = states.overrides(self.key, ranges, reading);
    let mut counts = match base {
      None => smallvec![0; alphabet.n_canonical()],
      Some(base) => root_counts[&base].count(states.partition.root_sequence(), &remaining, listed),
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

  /// Single character-recovery rule shared by indexed point and range ancestral reads:
  /// an absent canonical index entry recovers a non-canonical root character for nodes inside the
  /// partition, and otherwise falls back to `alphabet.unknown()`.
  #[inline]
  fn recover_ancestral_char(&self, in_partition: bool, pos: usize, state: Option<AsciiChar>) -> AsciiChar {
    state.unwrap_or_else(|| {
      let alphabet = &self.states.partition.alphabet;
      let root_seq = self.states.partition.root_sequence();
      if in_partition && pos < root_seq.len() && !alphabet.is_canonical(root_seq[pos]) {
        root_seq[pos]
      } else {
        alphabet.unknown()
      }
    })
  }

  /// The states of the node on the ranges, read through deletions, as `fn count_ancestral_states()` counts them.
  pub(crate) fn for_each_ancestral_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    let alphabet = &self.states.partition.alphabet;
    let in_partition = self.states.partition.obs_nodes().contains_key(self.key);
    self
      .states
      .composition
      .for_each_ancestral_range(alphabet, self.key, ranges, &mut |pos, state| {
        visit(pos, self.recover_ancestral_char(in_partition, pos, state));
      });
  }

  /// Visits every sorted position in `points` in `Ancestral` mode in one descent of `CompositionIndex`.
  pub(crate) fn for_each_ancestral_point(&self, points: &[usize], visit: &mut dyn FnMut(usize, AsciiChar)) {
    let alphabet = &self.states.partition.alphabet;
    let in_partition = self.states.partition.obs_nodes().contains_key(self.key);
    self
      .states
      .composition
      .for_each_ancestral_point(alphabet, self.key, points, &mut |pos, state| {
        visit(pos, self.recover_ancestral_char(in_partition, pos, state));
      });
  }

  /// Independent overrides-replay oracle for `Ancestral` reads, retained in test builds.
  #[cfg(test)]
  pub(crate) fn for_each_ancestral_replay(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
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
    let base = base.map(|_| self.states.partition.root_sequence());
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

#[cfg(test)]
struct BlockCounts {
  n_states: usize,
  index: AsciiTable<u8>,
  cumulative: Vec<usize>,
}

#[cfg(test)]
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

#[cfg(test)]
#[derive(Clone, Debug)]
pub(crate) struct RecordedCountQuery {
  pub(crate) key: GraphNodeKey,
  pub(crate) mode: CompositionMode,
  pub(crate) ranges: Vec<(usize, usize)>,
  pub(crate) listed: Vec<usize>,
  pub(crate) counts: SmallVec<[usize; INLINE_STATES]>,
}

#[cfg(test)]
static COUNT_TRACE_ENABLED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

#[cfg(test)]
static COUNT_TRACE: parking_lot::Mutex<Option<Vec<RecordedCountQuery>>> = parking_lot::Mutex::new(None);

#[cfg(test)]
pub(crate) fn trace_count_queries<T>(run: impl FnOnce() -> T) -> (T, Vec<RecordedCountQuery>) {
  struct Guard;
  impl Drop for Guard {
    fn drop(&mut self) {
      COUNT_TRACE_ENABLED.store(false, std::sync::atomic::Ordering::Release);
      *COUNT_TRACE.lock() = None;
    }
  }
  *COUNT_TRACE.lock() = Some(Vec::new());
  COUNT_TRACE_ENABLED.store(true, std::sync::atomic::Ordering::Release);
  let guard = Guard;
  let output = run();
  COUNT_TRACE_ENABLED.store(false, std::sync::atomic::Ordering::Release);
  let recorded = COUNT_TRACE.lock().take().unwrap_or_default();
  drop(guard);
  (output, recorded)
}

#[cfg(test)]
fn record_count_query(
  key: GraphNodeKey,
  mode: CompositionMode,
  ranges: &[(usize, usize)],
  listed: &[usize],
  counts: &SmallVec<[usize; INLINE_STATES]>,
) {
  if !COUNT_TRACE_ENABLED.load(std::sync::atomic::Ordering::Acquire) {
    return;
  }
  let mut guard = COUNT_TRACE.lock();
  if let Some(trace) = guard.as_mut() {
    trace.push(RecordedCountQuery {
      key,
      mode,
      ranges: ranges.to_vec(),
      listed: listed.to_vec(),
      counts: counts.clone(),
    });
  }
}
