//! Persistent block-tree composition index for sparse Fitch sequences.
//!
//! Stores a partition's sparse sequence history in partition-local coordinates inside a compact arena of 64-position
//! blocks so interval canonical-letter counts in `States`, `Reference` and `Ancestral` modes can be answered without
//! walking to the root or scanning long indel payloads.

use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{InsertionSource, SparseTreeSources};
use crate::partition::storage::sparse::{INLINE_STATES, SparseEdgeObs};
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use std::collections::BTreeMap;
#[cfg(test)]
use std::collections::BTreeSet;
#[cfg(test)]
use std::mem::size_of;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, AsciiTable};
use treetime_utils::interval::range_union::range_union;

const BLOCK_SHIFT: usize = 6;
const BLOCK_LEN: usize = 1 << BLOCK_SHIFT;
const BLOCK_MASK: usize = BLOCK_LEN - 1;

/// Indels up to one block are written directly into boundary leaf blocks without allocating an indexed literal.
const SHORT_LITERAL_THRESHOLD: usize = BLOCK_LEN;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct NodeId(u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct LeafId(u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct LitId(u32);

const EMPTY_NODE: NodeId = NodeId(0);

/// Reading mode for interval canonical-letter counts, matching `PathStates::overrides`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum CompositionMode {
  /// Mask nonroot unknowns after applying edge edits; deletions have no canonical count.
  States,
  /// Inherit through unknown masks; deletions have no canonical count.
  Reference,
  /// Inherit through unknown masks; deletions supply their stored letters; unresolved root positions use the
  /// querying node's readable descendant insertion source where present, then `root_sequence`.
  Ancestral,
}

/// Structural and estimated memory statistics for a built [`CompositionIndex`].
#[cfg(test)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct CompositionIndexStats {
  pub(crate) partition_nodes: usize,
  pub(crate) length: usize,
  pub(crate) n_blocks: usize,
  pub(crate) height: usize,
  pub(crate) unique_branches: usize,
  pub(crate) unique_leaves: usize,
  pub(crate) unique_literal_slices: usize,
  pub(crate) unique_fills: usize,
  pub(crate) unique_empties: usize,
  pub(crate) unique_literals: usize,
  pub(crate) literal_bytes: usize,
  pub(crate) tree_node_bytes: usize,
  pub(crate) total_estimated_bytes: usize,
  pub(crate) distinct_root_handles: usize,
}

/// Computes a deterministic fingerprint of the partition's inheritance topology and dimensions so a cached index is
/// never silently reused if the underlying graph changed externally.
pub(crate) fn topology_fingerprint(partition: &PartitionMarginalSparse, schedule: &GraphSchedule<'_>) -> u64 {
  const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
  const FNV_PRIME: u64 = 0x0100_0000_01b3;
  let mut hash = FNV_OFFSET;
  let mut mix = |value: u64| {
    hash ^= value;
    hash = hash.wrapping_mul(FNV_PRIME);
  };
  mix(u64::try_from(partition.length).unwrap_or(u64::MAX));
  mix(u64::try_from(partition.alphabet.n_canonical()).unwrap_or(u64::MAX));
  for &key in schedule.preorder() {
    if !partition.obs_nodes().contains_key(key) {
      continue;
    }
    mix(u64::try_from(key.as_usize()).unwrap_or(u64::MAX));
    match partition.inheritance().parent(schedule, key) {
      None => mix(0),
      Some((_, parent, edge)) => {
        mix(1);
        mix(u64::try_from(parent.as_usize()).unwrap_or(u64::MAX));
        mix(u64::try_from(edge.as_usize()).unwrap_or(u64::MAX));
      },
    }
  }
  hash
}

/// Immutable persistent composition index over one sparse partition snapshot.
#[derive(Clone, Debug)]
pub(crate) struct CompositionIndex {
  length: usize,
  n_states: usize,
  fingerprint: u64,
  has_observed: bool,
  storage: Storage,
}

#[derive(Clone, Debug)]
enum Storage {
  Dna4(Snapshot<Dna4>),
  Generic(Snapshot<Generic>),
}

impl CompositionIndex {
  /// Builds an immutable composition index with all three reading modes (`States`, `Reference`, `Ancestral`).
  #[cfg(test)]
  pub(crate) fn new(partition: &PartitionMarginalSparse, schedule: &GraphSchedule<'_>) -> Result<Self, Report> {
    Self::build_modes(partition, schedule, true)
  }

  /// Builds an immutable composition index with `Ancestral` for all nodes plus `States`/`Reference` at partition
  /// roots (which share the root sequence). Nonroot `States`/`Reference` views can be upgraded on demand.
  pub(crate) fn new_ancestral(
    partition: &PartitionMarginalSparse,
    schedule: &GraphSchedule<'_>,
  ) -> Result<Self, Report> {
    Self::build_modes(partition, schedule, false)
  }

  /// Builds an immutable composition index with `Ancestral` (and root `States`/`Reference`) from pre-extracted
  /// partition sources, avoiding recomputing `SparseTreeSources::new`.
  pub(crate) fn new_ancestral_from_sources(
    partition: &PartitionMarginalSparse,
    preorder: &[GraphNodeKey],
    parents: &NodeMap<(GraphNodeKey, GraphEdgeKey)>,
    sources: &NodeMap<Vec<((usize, usize), InsertionSource)>>,
    fingerprint: u64,
  ) -> Result<Self, Report> {
    Self::build_from_sources(partition, preorder, parents, sources, fingerprint, false)
  }

  /// Builds an immutable composition index with all three reading modes from pre-extracted partition sources.
  pub(crate) fn new_from_sources(
    partition: &PartitionMarginalSparse,
    preorder: &[GraphNodeKey],
    parents: &NodeMap<(GraphNodeKey, GraphEdgeKey)>,
    sources: &NodeMap<Vec<((usize, usize), InsertionSource)>>,
    fingerprint: u64,
  ) -> Result<Self, Report> {
    Self::build_from_sources(partition, preorder, parents, sources, fingerprint, true)
  }

  fn build_from_sources(
    partition: &PartitionMarginalSparse,
    preorder: &[GraphNodeKey],
    parents: &NodeMap<(GraphNodeKey, GraphEdgeKey)>,
    sources: &NodeMap<Vec<((usize, usize), InsertionSource)>>,
    fingerprint: u64,
    include_observed: bool,
  ) -> Result<Self, Report> {
    let length = partition.length;
    let _ = u32::try_from(length)
      .map_err(|err| make_internal_report!("Partition length {length} exceeds checked u32 counters: {err}"))?;
    if partition.root_sequence().len() < length {
      return Err(make_internal_report!(
        "Root sequence length {} is shorter than partition length {length}",
        partition.root_sequence().len()
      ));
    }
    let (n_states, table) = canonical_table(&partition.alphabet)?;
    let storage = if n_states == 4 {
      Storage::Dna4(Snapshot::build(
        Dna4,
        partition,
        preorder,
        parents,
        sources,
        &table,
        include_observed,
      )?)
    } else {
      Storage::Generic(Snapshot::build(
        Generic { n_states },
        partition,
        preorder,
        parents,
        sources,
        &table,
        include_observed,
      )?)
    };
    Ok(Self {
      length,
      n_states,
      fingerprint,
      has_observed: include_observed,
      storage,
    })
  }

  fn build_modes(
    partition: &PartitionMarginalSparse,
    schedule: &GraphSchedule<'_>,
    include_observed: bool,
  ) -> Result<Self, Report> {
    let length = partition.length;
    let _ = u32::try_from(length)
      .map_err(|err| make_internal_report!("Partition length {length} exceeds checked u32 counters: {err}"))?;
    if partition.root_sequence().len() < length {
      return Err(make_internal_report!(
        "Root sequence length {} is shorter than partition length {length}",
        partition.root_sequence().len()
      ));
    }
    let (n_states, table) = canonical_table(&partition.alphabet)?;
    let tree = SparseTreeSources::new(partition, schedule)?;
    let fingerprint = topology_fingerprint(partition, schedule);
    let storage = if n_states == 4 {
      Storage::Dna4(Snapshot::build(
        Dna4,
        partition,
        &tree.preorder,
        &tree.parents,
        &tree.sources,
        &table,
        include_observed,
      )?)
    } else {
      Storage::Generic(Snapshot::build(
        Generic { n_states },
        partition,
        &tree.preorder,
        &tree.parents,
        &tree.sources,
        &table,
        include_observed,
      )?)
    };
    Ok(Self {
      length,
      n_states,
      fingerprint,
      has_observed: include_observed,
      storage,
    })
  }

  pub(crate) fn topology_fingerprint(&self) -> u64 {
    self.fingerprint
  }

  /// Whether this snapshot can answer queries for `(key, mode)` without upgrading to full observed modes.
  pub(crate) fn supports(&self, key: GraphNodeKey, mode: CompositionMode) -> bool {
    if self.has_observed || mode == CompositionMode::Ancestral {
      return true;
    }
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.supports_observed_at(key),
      Storage::Generic(snapshot) => snapshot.supports_observed_at(key),
    }
  }

  #[cfg(test)]
  pub(crate) fn length(&self) -> usize {
    self.length
  }

  #[cfg(test)]
  pub(crate) fn n_states(&self) -> usize {
    self.n_states
  }

  #[cfg(test)]
  pub(crate) fn node(&self, key: GraphNodeKey) -> CompositionNodeView<'_> {
    CompositionNodeView { index: self, key }
  }

  #[cfg(test)]
  pub(crate) fn count_interval(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    start: usize,
    end: usize,
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    if end > self.length {
      return Err(make_internal_report!(
        "Interval [{start}, {end}) exceeds partition length {}",
        self.length
      ));
    }
    if start >= end {
      return Ok(smallvec![0; self.n_states]);
    }
    self.count_normalized(key, mode, &[(start, end)], &[])
  }

  #[cfg(test)]
  pub(crate) fn count_ranges(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    for &(start, end) in ranges {
      if end > self.length {
        return Err(make_internal_report!(
          "Interval [{start}, {end}) exceeds partition length {}",
          self.length
        ));
      }
    }
    if ranges.is_empty() || self.length == 0 {
      return Ok(smallvec![0; self.n_states]);
    }
    let is_clean = ranges.iter().all(|&(start, end)| start < end) && ranges.is_sorted_by(|a, b| a.1 < b.0);
    if is_clean {
      return self.count_normalized(key, mode, ranges, listed);
    }
    let valid: Vec<(usize, usize)> = ranges.iter().copied().filter(|&(start, end)| start < end).collect();
    if valid.is_empty() {
      return Ok(smallvec![0; self.n_states]);
    }
    let normalized = range_union(&[valid]);
    self.count_normalized(key, mode, &normalized, listed)
  }

  /// Returns the canonical state at a single site `pos` in `mode`, `Ok(None)` if `pos` is out of bounds, the node is
  /// outside this partition, or the site holds no canonical state, and `Err` if `mode` is unavailable for an
  /// in-partition node.
  pub(crate) fn state_at(
    &self,
    alphabet: &Alphabet,
    key: GraphNodeKey,
    mode: CompositionMode,
    pos: usize,
  ) -> Result<Option<AsciiChar>, Report> {
    if pos >= self.length {
      return Ok(None);
    }
    let state = match &self.storage {
      Storage::Dna4(snapshot) => snapshot.state_at(key, mode, pos)?,
      Storage::Generic(snapshot) => snapshot.state_at(key, mode, pos)?,
    };
    Ok(state.and_then(|s| alphabet.canonical().nth(usize::from(s))))
  }

  /// Returns sorted, disjoint, coalesced sub-ranges of `ranges` where `key` has no canonical state in `Ancestral`
  /// mode (always present in every `CompositionIndex`). Out-of-partition nodes treat all positions as non-canonical.
  pub(crate) fn ancestral_non_canonical_ranges(&self, key: GraphNodeKey, ranges: &[(usize, usize)]) -> Vec<(usize, usize)> {
    if ranges.is_empty() {
      return Vec::new();
    }
    let normalized = normalize_ranges_for_query(ranges);
    if normalized.is_empty() {
      return Vec::new();
    }
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.ancestral_non_canonical_ranges(key, &normalized),
      Storage::Generic(snapshot) => snapshot.ancestral_non_canonical_ranges(key, &normalized),
    }
  }

  /// Mode-checked version of `ancestral_non_canonical_ranges` for any [`CompositionMode`].
  #[cfg(test)]
  pub(crate) fn non_canonical_ranges(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
  ) -> Result<Vec<(usize, usize)>, Report> {
    if !self.supports(key, mode) {
      return Err(make_internal_report!(
        "CompositionIndex does not hold {:?} mode for node {key}",
        mode
      ));
    }
    if ranges.is_empty() {
      return Ok(Vec::new());
    }
    let normalized = normalize_ranges_for_query(ranges);
    if normalized.is_empty() {
      return Ok(Vec::new());
    }
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.non_canonical_ranges(key, mode, &normalized),
      Storage::Generic(snapshot) => snapshot.non_canonical_ranges(key, mode, &normalized),
    }
  }

  /// Visits every sorted position in `points` in `Ancestral` mode in one descent of the persistent arena, passing
  /// `Some(canonical_char)` or `None` when the position has no canonical state.
  pub(crate) fn for_each_ancestral_point(
    &self,
    alphabet: &Alphabet,
    key: GraphNodeKey,
    points: &[usize],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) {
    if points.is_empty() {
      return;
    }
    debug_assert!(points.is_sorted(), "point queries must be sorted ascending");
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.for_each_ancestral_point(key, points, &canonical, visit),
      Storage::Generic(snapshot) => snapshot.for_each_ancestral_point(key, points, &canonical, visit),
    }
  }

  /// Visits every position in `ranges` in `Ancestral` mode in ascending position order, passing `Some(canonical_char)`
  /// or `None` when the position has no canonical state.
  pub(crate) fn for_each_ancestral_range(
    &self,
    alphabet: &Alphabet,
    key: GraphNodeKey,
    ranges: &[(usize, usize)],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) {
    if ranges.is_empty() {
      return;
    }
    let normalized = normalize_ranges_for_query(ranges);
    if normalized.is_empty() {
      return;
    }
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.for_each_ancestral_range(key, &normalized, &canonical, visit),
      Storage::Generic(snapshot) => snapshot.for_each_ancestral_range(key, &normalized, &canonical, visit),
    }
  }

  /// Mode-checked version of `for_each_ancestral_point` for any [`CompositionMode`].
  #[cfg(test)]
  pub(crate) fn for_each_point_state(
    &self,
    alphabet: &Alphabet,
    key: GraphNodeKey,
    mode: CompositionMode,
    points: &[usize],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) -> Result<(), Report> {
    if !self.supports(key, mode) {
      return Err(make_internal_report!(
        "CompositionIndex does not hold {:?} mode for node {key}",
        mode
      ));
    }
    if points.is_empty() {
      return Ok(());
    }
    debug_assert!(points.is_sorted(), "point queries must be sorted ascending");
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.for_each_point_state(key, mode, points, &canonical, visit),
      Storage::Generic(snapshot) => snapshot.for_each_point_state(key, mode, points, &canonical, visit),
    }
  }

  /// Mode-checked version of `for_each_ancestral_range` for any [`CompositionMode`].
  #[cfg(test)]
  pub(crate) fn for_each_range_state(
    &self,
    alphabet: &Alphabet,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) -> Result<(), Report> {
    if !self.supports(key, mode) {
      return Err(make_internal_report!(
        "CompositionIndex does not hold {:?} mode for node {key}",
        mode
      ));
    }
    if ranges.is_empty() {
      return Ok(());
    }
    let normalized = normalize_ranges_for_query(ranges);
    if normalized.is_empty() {
      return Ok(());
    }
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.for_each_range_state(key, mode, &normalized, &canonical, visit),
      Storage::Generic(snapshot) => snapshot.for_each_range_state(key, mode, &normalized, &canonical, visit),
    }
  }

  /// Counts canonical states on `ranges` (clamping endpoints to `self.length`), returning `Err` if `mode` is not
  /// available for an in-partition node. Out-of-partition nodes and genuinely empty intervals return `Ok(zeros)`.
  pub(crate) fn count_ranges_clamped(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    if !self.supports(key, mode) {
      return Err(make_internal_report!(
        "CompositionIndex does not hold {:?} mode for node {key}",
        mode
      ));
    }
    if ranges.is_empty() || self.length == 0 {
      return Ok(smallvec![0; self.n_states]);
    }
    let is_clean = ranges
      .iter()
      .all(|&(start, end)| start < end && end <= self.length)
      && ranges.is_sorted_by(|a, b| a.1 < b.0);
    if is_clean {
      return self.count_normalized_checked(key, mode, ranges, listed);
    }
    let valid: Vec<(usize, usize)> = ranges
      .iter()
      .filter_map(|&(start, end)| {
        debug_assert!(end <= self.length, "Interval [{start}, {end}) exceeds length {}", self.length);
        let end = end.min(self.length);
        (start < end).then_some((start, end))
      })
      .collect();
    if valid.is_empty() {
      return Ok(smallvec![0; self.n_states]);
    }
    let normalized = range_union(&[valid]);
    self.count_normalized_checked(key, mode, &normalized, listed)
  }

  #[cfg(test)]
  fn count_normalized(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    if !self.supports(key, mode) {
      return Err(make_internal_report!(
        "CompositionIndex does not hold {:?} mode for nonroot node {key}",
        mode
      ));
    }
    if ranges.is_empty() || self.length == 0 {
      return Ok(smallvec![0; self.n_states]);
    }
    self.count_normalized_checked(key, mode, ranges, listed)
  }

  fn count_normalized_checked(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    debug_assert!(
      listed.is_sorted_by(|a, b| a < b),
      "listed exclusions must be sorted and unique"
    );
    let low = ranges[0].0;
    let high = ranges[ranges.len() - 1].1;
    let clipped_listed = clip_listed(listed, low, high);
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.count(key, mode, ranges, clipped_listed),
      Storage::Generic(snapshot) => snapshot.count(key, mode, ranges, clipped_listed),
    }
  }

  #[cfg(test)]
  pub(crate) fn stats(&self) -> CompositionIndexStats {
    match &self.storage {
      Storage::Dna4(snapshot) => snapshot.stats(),
      Storage::Generic(snapshot) => snapshot.stats(),
    }
  }
}

/// Borrowed view of one node in a [`CompositionIndex`].
#[cfg(test)]
#[derive(Clone, Copy)]
pub(crate) struct CompositionNodeView<'a> {
  index: &'a CompositionIndex,
  key: GraphNodeKey,
}

#[cfg(test)]
impl CompositionNodeView<'_> {
  pub(crate) fn count_interval(
    &self,
    mode: CompositionMode,
    start: usize,
    end: usize,
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.index.count_interval(self.key, mode, start, end)
  }

  #[cfg(test)]
  pub(crate) fn count_ranges(
    &self,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.index.count_ranges(self.key, mode, ranges, listed)
  }

  pub(crate) fn count_states(
    &self,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.count_ranges(CompositionMode::States, ranges, listed)
  }

  pub(crate) fn count_reference_states(
    &self,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.count_ranges(CompositionMode::Reference, ranges, listed)
  }

  pub(crate) fn count_ancestral_states(
    &self,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    self.count_ranges(CompositionMode::Ancestral, ranges, listed)
  }
}

fn canonical_table(alphabet: &Alphabet) -> Result<(usize, AsciiTable<u8>), Report> {
  let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
  let n_states = canonical.len();
  if n_states >= usize::from(u8::MAX) {
    return Err(make_internal_report!(
      "Alphabet canonical width {n_states} exceeds u8 state indices"
    ));
  }
  let table = AsciiTable::from_fn(|c| {
    canonical
      .iter()
      .position(|&state| state == c)
      .and_then(|index| u8::try_from(index).ok())
      .unwrap_or(u8::MAX)
  });
  Ok((n_states, table))
}

#[inline]
fn low_bits_mask(len: usize) -> u64 {
  debug_assert!(len <= BLOCK_LEN);
  if len == BLOCK_LEN {
    u64::MAX
  } else {
    (1_u64 << len) - 1
  }
}

#[inline]
fn bit_mask(start: usize, end: usize) -> u64 {
  debug_assert!(start <= end && end <= BLOCK_LEN);
  let len = end - start;
  if len == 0 {
    0
  } else {
    low_bits_mask(len) << start
  }
}

#[inline]
fn checked_u32(value: usize) -> u32 {
  debug_assert!(value <= usize::try_from(u32::MAX).unwrap_or(usize::MAX));
  u32::try_from(value).unwrap_or(u32::MAX)
}

#[inline]
fn extract_bits(lo_word: u64, hi_word: u64, src_bit: usize, len: usize) -> u64 {
  let lo = lo_word >> src_bit;
  let combined = if src_bit + len > BLOCK_LEN {
    lo | (hi_word << (BLOCK_LEN - src_bit))
  } else {
    lo
  };
  combined & low_bits_mask(len)
}

// ---------------------------------------------------------------------------
// Alphabet-specialized storage representations (4-state DNA vs generic)
// ---------------------------------------------------------------------------

trait Repr: Copy + std::fmt::Debug {
  type StoredCounts: Clone + std::fmt::Debug + AsRef<[u32]>;
  type LeafMasks: Clone + PartialEq + Eq + std::fmt::Debug;
  type Literal: Clone + std::fmt::Debug;

  fn n_states(self) -> usize;
  fn add_stored_counts(self, left: &[u32], right: &[u32]) -> Self::StoredCounts;
  fn zero_leaf(self) -> Self::LeafMasks;
  fn fill_leaf(self, state: u8, len: usize) -> Self::LeafMasks;
  fn leaf_is_empty(self, leaf: &Self::LeafMasks) -> bool;
  fn leaf_any_mask(self, leaf: &Self::LeafMasks) -> u64;
  fn leaf_counts(self, leaf: &Self::LeafMasks, mask: u64, dst: &mut [u32]);
  fn leaf_state_at(self, leaf: &Self::LeafMasks, bit: usize) -> Option<u8>;
  fn leaf_clear_mask(self, leaf: &mut Self::LeafMasks, mask: u64);
  fn leaf_or_state_mask(self, leaf: &mut Self::LeafMasks, state: u8, mask: u64);
  #[cfg(test)]
  fn leaf_heap_bytes(self) -> usize;
  #[cfg(test)]
  fn branch_heap_bytes(self) -> usize;
  fn build_literal(self, seq: &[AsciiChar], table: &AsciiTable<u8>) -> Result<Self::Literal, Report>;
  #[cfg(test)]
  fn literal_bytes(self, lit: &Self::Literal) -> usize;
  fn literal_count_range(self, lit: &Self::Literal, start: usize, end: usize, dst: &mut [u32]);
  fn literal_non_canonical_ranges(
    self,
    lit: &Self::Literal,
    start: usize,
    end: usize,
    base_pos: usize,
    out: &mut Vec<(usize, usize)>,
  );
  fn literal_state_at(self, lit: &Self::Literal, pos: usize) -> Option<u8>;
  fn literal_extract_block(self, lit: &Self::Literal, src_offset: usize, len: usize) -> Self::LeafMasks;
  fn literal_copy_into_leaf(
    self,
    lit: &Self::Literal,
    src_offset: usize,
    dst_bit: usize,
    len: usize,
    leaf: &mut Self::LeafMasks,
  );
}

#[derive(Clone, Copy, Debug)]
struct Dna4;

#[derive(Clone, Debug)]
struct DnaLiteral {
  len: usize,
  masks: Vec<[u64; 4]>,
  cumulative: Vec<[u32; 4]>,
}

impl Repr for Dna4 {
  type StoredCounts = [u32; 4];
  type LeafMasks = [u64; 4];
  type Literal = DnaLiteral;

  #[inline]
  fn n_states(self) -> usize {
    4
  }

  #[inline]
  fn add_stored_counts(self, left: &[u32], right: &[u32]) -> [u32; 4] {
    if let ([l0, l1, l2, l3, ..], [r0, r1, r2, r3, ..]) = (left, right) {
      [*l0 + *r0, *l1 + *r1, *l2 + *r2, *l3 + *r3]
    } else {
      [0; 4]
    }
  }

  #[inline]
  fn zero_leaf(self) -> [u64; 4] {
    [0; 4]
  }

  #[inline]
  fn fill_leaf(self, state: u8, len: usize) -> [u64; 4] {
    let mut masks = [0_u64; 4];
    masks[usize::from(state)] = low_bits_mask(len);
    masks
  }

  #[inline]
  fn leaf_is_empty(self, leaf: &[u64; 4]) -> bool {
    self.leaf_any_mask(leaf) == 0
  }

  #[inline]
  fn leaf_any_mask(self, leaf: &[u64; 4]) -> u64 {
    leaf[0] | leaf[1] | leaf[2] | leaf[3]
  }

  #[inline]
  fn leaf_counts(self, leaf: &[u64; 4], mask: u64, dst: &mut [u32]) {
    if let [d0, d1, d2, d3, ..] = dst {
      *d0 += (leaf[0] & mask).count_ones();
      *d1 += (leaf[1] & mask).count_ones();
      *d2 += (leaf[2] & mask).count_ones();
      *d3 += (leaf[3] & mask).count_ones();
    }
  }

  #[inline]
  fn leaf_state_at(self, leaf: &[u64; 4], bit: usize) -> Option<u8> {
    let bit_mask = 1_u64 << bit;
    for (state, &word) in leaf.iter().enumerate() {
      if word & bit_mask != 0 {
        return u8::try_from(state).ok();
      }
    }
    None
  }

  #[inline]
  fn leaf_clear_mask(self, leaf: &mut [u64; 4], mask: u64) {
    let keep = !mask;
    leaf[0] &= keep;
    leaf[1] &= keep;
    leaf[2] &= keep;
    leaf[3] &= keep;
  }

  #[inline]
  fn leaf_or_state_mask(self, leaf: &mut [u64; 4], state: u8, mask: u64) {
    leaf[usize::from(state)] |= mask;
  }

  #[cfg(test)]
  #[inline]
  fn leaf_heap_bytes(self) -> usize {
    0
  }

  #[cfg(test)]
  #[inline]
  fn branch_heap_bytes(self) -> usize {
    0
  }

  fn build_literal(self, seq: &[AsciiChar], table: &AsciiTable<u8>) -> Result<DnaLiteral, Report> {
    let _ = u32::try_from(seq.len())
      .map_err(|err| make_internal_report!("Literal length {} exceeds checked u32 counters: {err}", seq.len()))?;
    let n_blocks = seq.len().div_ceil(BLOCK_LEN);
    let mut masks = Vec::with_capacity(n_blocks);
    let mut cumulative = Vec::with_capacity(n_blocks + 1);
    let mut running = [0_u32; 4];
    cumulative.push(running);
    for chunk in seq.chunks(BLOCK_LEN) {
      let mut block = [0_u64; 4];
      for (bit, &ch) in chunk.iter().enumerate() {
        let state = usize::from(table[ch]);
        if state < 4 {
          block[state] |= 1_u64 << bit;
        }
      }
      for s in 0..4 {
        running[s] += block[s].count_ones();
      }
      masks.push(block);
      cumulative.push(running);
    }
    Ok(DnaLiteral {
      len: seq.len(),
      masks,
      cumulative,
    })
  }

  #[cfg(test)]
  fn literal_bytes(self, lit: &DnaLiteral) -> usize {
    size_of::<DnaLiteral>() + lit.masks.len() * size_of::<[u64; 4]>() + lit.cumulative.len() * size_of::<[u32; 4]>()
  }

  #[inline]
  fn literal_count_range(self, lit: &DnaLiteral, start: usize, end: usize, dst: &mut [u32]) {
    if start >= end {
      return;
    }
    debug_assert!(end <= lit.len);
    let first_blk = start >> BLOCK_SHIFT;
    let last_blk = (end - 1) >> BLOCK_SHIFT;
    if first_blk == last_blk {
      let mask = bit_mask(start & BLOCK_MASK, ((end - 1) & BLOCK_MASK) + 1);
      self.leaf_counts(&lit.masks[first_blk], mask, dst);
      return;
    }
    let lo_mask = bit_mask(start & BLOCK_MASK, BLOCK_LEN);
    self.leaf_counts(&lit.masks[first_blk], lo_mask, dst);
    if first_blk + 1 < last_blk {
      let below = &lit.cumulative[first_blk + 1];
      let above = &lit.cumulative[last_blk];
      for s in 0..4 {
        dst[s] += above[s] - below[s];
      }
    }
    let hi_mask = bit_mask(0, ((end - 1) & BLOCK_MASK) + 1);
    self.leaf_counts(&lit.masks[last_blk], hi_mask, dst);
  }

  fn literal_non_canonical_ranges(
    self,
    lit: &DnaLiteral,
    start: usize,
    end: usize,
    base_pos: usize,
    out: &mut Vec<(usize, usize)>,
  ) {
    if start >= end {
      return;
    }
    debug_assert!(end <= lit.len);
    let first_blk = start >> BLOCK_SHIFT;
    let last_blk = (end - 1) >> BLOCK_SHIFT;
    if first_blk == last_blk {
      let s_bit = start & BLOCK_MASK;
      let e_bit = ((end - 1) & BLOCK_MASK) + 1;
      let qmask = bit_mask(s_bit, e_bit);
      let empty = !self.leaf_any_mask(&lit.masks[first_blk]) & qmask;
      if empty != 0 {
        emit_bit_runs(empty, base_pos - s_bit, out);
      }
      return;
    }
    let s_bit = start & BLOCK_MASK;
    let lo_mask = bit_mask(s_bit, BLOCK_LEN);
    let lo_empty = !self.leaf_any_mask(&lit.masks[first_blk]) & lo_mask;
    if lo_empty != 0 {
      emit_bit_runs(lo_empty, base_pos - s_bit, out);
    }
    if first_blk + 1 < last_blk {
      let below = &lit.cumulative[first_blk + 1];
      let above = &lit.cumulative[last_blk];
      let canonical_total: usize = (0..4)
        .map(|s| usize::try_from(above[s] - below[s]).unwrap_or(0))
        .sum();
      let expected = (last_blk - (first_blk + 1)) << BLOCK_SHIFT;
      if canonical_total == 0 {
        let int_start = base_pos + (((first_blk + 1) << BLOCK_SHIFT) - start);
        push_coalesced(out, int_start, int_start + expected);
      } else if canonical_total < expected {
        for blk in (first_blk + 1)..last_blk {
          let empty = !self.leaf_any_mask(&lit.masks[blk]);
          if empty != 0 {
            let blk_pos = base_pos + ((blk << BLOCK_SHIFT) - start);
            emit_bit_runs(empty, blk_pos, out);
          }
        }
      }
    }
    let e_bit = ((end - 1) & BLOCK_MASK) + 1;
    let hi_mask = bit_mask(0, e_bit);
    let hi_empty = !self.leaf_any_mask(&lit.masks[last_blk]) & hi_mask;
    if hi_empty != 0 {
      let blk_pos = base_pos + ((last_blk << BLOCK_SHIFT) - start);
      emit_bit_runs(hi_empty, blk_pos, out);
    }
  }

  #[inline]
  fn literal_state_at(self, lit: &DnaLiteral, pos: usize) -> Option<u8> {
    let blk = &lit.masks[pos >> BLOCK_SHIFT];
    let bit = 1_u64 << (pos & BLOCK_MASK);
    for s in 0..4 {
      if (blk[s] & bit) != 0 {
        return u8::try_from(s).ok();
      }
    }
    None
  }

  #[inline]
  fn literal_extract_block(self, lit: &DnaLiteral, src_offset: usize, len: usize) -> [u64; 4] {
    if len == 0 {
      return [0; 4];
    }
    let src_blk = src_offset >> BLOCK_SHIFT;
    let src_bit = src_offset & BLOCK_MASK;
    let lo = &lit.masks[src_blk];
    if src_bit + len > BLOCK_LEN {
      let hi = &lit.masks[src_blk + 1];
      [
        extract_bits(lo[0], hi[0], src_bit, len),
        extract_bits(lo[1], hi[1], src_bit, len),
        extract_bits(lo[2], hi[2], src_bit, len),
        extract_bits(lo[3], hi[3], src_bit, len),
      ]
    } else {
      let mask = low_bits_mask(len);
      [
        (lo[0] >> src_bit) & mask,
        (lo[1] >> src_bit) & mask,
        (lo[2] >> src_bit) & mask,
        (lo[3] >> src_bit) & mask,
      ]
    }
  }

  #[inline]
  fn literal_copy_into_leaf(
    self,
    lit: &DnaLiteral,
    src_offset: usize,
    dst_bit: usize,
    len: usize,
    leaf: &mut [u64; 4],
  ) {
    if len == 0 {
      return;
    }
    let extracted = self.literal_extract_block(lit, src_offset, len);
    let clear = !(low_bits_mask(len) << dst_bit);
    for s in 0..4 {
      leaf[s] = (leaf[s] & clear) | (extracted[s] << dst_bit);
    }
  }
}

#[derive(Clone, Copy, Debug)]
struct Generic {
  n_states: usize,
}

#[derive(Clone, Debug)]
struct GenericLiteral {
  n_states: usize,
  len: usize,
  masks: Vec<u64>,
  cumulative: Vec<u32>,
}

impl Repr for Generic {
  type StoredCounts = Box<[u32]>;
  type LeafMasks = Box<[u64]>;
  type Literal = GenericLiteral;

  #[inline]
  fn n_states(self) -> usize {
    self.n_states
  }

  fn add_stored_counts(self, left: &[u32], right: &[u32]) -> Box<[u32]> {
    left.iter().zip(right).map(|(&a, &b)| a + b).collect()
  }

  fn zero_leaf(self) -> Box<[u64]> {
    vec![0_u64; self.n_states].into_boxed_slice()
  }

  fn fill_leaf(self, state: u8, len: usize) -> Box<[u64]> {
    let mut masks = vec![0_u64; self.n_states].into_boxed_slice();
    masks[usize::from(state)] = low_bits_mask(len);
    masks
  }

  fn leaf_is_empty(self, leaf: &Box<[u64]>) -> bool {
    self.leaf_any_mask(leaf) == 0
  }

  fn leaf_any_mask(self, leaf: &Box<[u64]>) -> u64 {
    leaf.iter().fold(0_u64, |acc, &word| acc | word)
  }

  fn leaf_counts(self, leaf: &Box<[u64]>, mask: u64, dst: &mut [u32]) {
    for (slot, &word) in dst.iter_mut().zip(leaf.iter()) {
      *slot += (word & mask).count_ones();
    }
  }

  fn leaf_state_at(self, leaf: &Box<[u64]>, bit: usize) -> Option<u8> {
    let bit_mask = 1_u64 << bit;
    for (state, &word) in leaf.iter().enumerate() {
      if word & bit_mask != 0 {
        return u8::try_from(state).ok();
      }
    }
    None
  }

  fn leaf_clear_mask(self, leaf: &mut Box<[u64]>, mask: u64) {
    let keep = !mask;
    for word in leaf.iter_mut() {
      *word &= keep;
    }
  }

  fn leaf_or_state_mask(self, leaf: &mut Box<[u64]>, state: u8, mask: u64) {
    leaf[usize::from(state)] |= mask;
  }

  #[cfg(test)]
  fn leaf_heap_bytes(self) -> usize {
    self.n_states * size_of::<u64>()
  }

  #[cfg(test)]
  fn branch_heap_bytes(self) -> usize {
    self.n_states * size_of::<u32>()
  }

  fn build_literal(self, seq: &[AsciiChar], table: &AsciiTable<u8>) -> Result<GenericLiteral, Report> {
    let _ = u32::try_from(seq.len())
      .map_err(|err| make_internal_report!("Literal length {} exceeds checked u32 counters: {err}", seq.len()))?;
    let n = self.n_states;
    let n_blocks = seq.len().div_ceil(BLOCK_LEN);
    let mut masks = vec![0_u64; n_blocks * n];
    let mut cumulative = Vec::with_capacity((n_blocks + 1) * n);
    let mut running = vec![0_u32; n];
    cumulative.extend_from_slice(&running);
    for (blk_idx, chunk) in seq.chunks(BLOCK_LEN).enumerate() {
      let base = blk_idx * n;
      for (bit, &ch) in chunk.iter().enumerate() {
        let state = usize::from(table[ch]);
        if state < n {
          masks[base + state] |= 1_u64 << bit;
        }
      }
      for s in 0..n {
        running[s] += masks[base + s].count_ones();
      }
      cumulative.extend_from_slice(&running);
    }
    Ok(GenericLiteral {
      n_states: n,
      len: seq.len(),
      masks,
      cumulative,
    })
  }

  #[cfg(test)]
  fn literal_bytes(self, lit: &GenericLiteral) -> usize {
    size_of::<GenericLiteral>() + lit.masks.len() * size_of::<u64>() + lit.cumulative.len() * size_of::<u32>()
  }

  fn literal_count_range(self, lit: &GenericLiteral, start: usize, end: usize, dst: &mut [u32]) {
    if start >= end {
      return;
    }
    debug_assert!(end <= lit.len);
    let n = lit.n_states;
    let first_blk = start >> BLOCK_SHIFT;
    let last_blk = (end - 1) >> BLOCK_SHIFT;
    if first_blk == last_blk {
      let mask = bit_mask(start & BLOCK_MASK, ((end - 1) & BLOCK_MASK) + 1);
      let base = first_blk * n;
      for (s, slot) in dst.iter_mut().enumerate() {
        *slot += (lit.masks[base + s] & mask).count_ones();
      }
      return;
    }
    let lo_mask = bit_mask(start & BLOCK_MASK, BLOCK_LEN);
    let lo_base = first_blk * n;
    for (s, slot) in dst.iter_mut().enumerate() {
      *slot += (lit.masks[lo_base + s] & lo_mask).count_ones();
    }
    if first_blk + 1 < last_blk {
      let below = (first_blk + 1) * n;
      let above = last_blk * n;
      for (s, slot) in dst.iter_mut().enumerate() {
        *slot += lit.cumulative[above + s] - lit.cumulative[below + s];
      }
    }
    let hi_mask = bit_mask(0, ((end - 1) & BLOCK_MASK) + 1);
    let hi_base = last_blk * n;
    for (s, slot) in dst.iter_mut().enumerate() {
      *slot += (lit.masks[hi_base + s] & hi_mask).count_ones();
    }
  }

  fn literal_non_canonical_ranges(
    self,
    lit: &GenericLiteral,
    start: usize,
    end: usize,
    base_pos: usize,
    out: &mut Vec<(usize, usize)>,
  ) {
    if start >= end {
      return;
    }
    debug_assert!(end <= lit.len);
    let n = lit.n_states;
    let block_any = |blk: usize| -> u64 {
      let base = blk * n;
      lit.masks[base..base + n].iter().fold(0_u64, |acc, &w| acc | w)
    };
    let first_blk = start >> BLOCK_SHIFT;
    let last_blk = (end - 1) >> BLOCK_SHIFT;
    if first_blk == last_blk {
      let s_bit = start & BLOCK_MASK;
      let e_bit = ((end - 1) & BLOCK_MASK) + 1;
      let qmask = bit_mask(s_bit, e_bit);
      let empty = !block_any(first_blk) & qmask;
      if empty != 0 {
        emit_bit_runs(empty, base_pos - s_bit, out);
      }
      return;
    }
    let s_bit = start & BLOCK_MASK;
    let lo_mask = bit_mask(s_bit, BLOCK_LEN);
    let lo_empty = !block_any(first_blk) & lo_mask;
    if lo_empty != 0 {
      emit_bit_runs(lo_empty, base_pos - s_bit, out);
    }
    if first_blk + 1 < last_blk {
      let below = (first_blk + 1) * n;
      let above = last_blk * n;
      let canonical_total: usize = (0..n)
        .map(|s| usize::try_from(lit.cumulative[above + s] - lit.cumulative[below + s]).unwrap_or(0))
        .sum();
      let expected = (last_blk - (first_blk + 1)) << BLOCK_SHIFT;
      if canonical_total == 0 {
        let int_start = base_pos + (((first_blk + 1) << BLOCK_SHIFT) - start);
        push_coalesced(out, int_start, int_start + expected);
      } else if canonical_total < expected {
        for blk in (first_blk + 1)..last_blk {
          let empty = !block_any(blk);
          if empty != 0 {
            let blk_pos = base_pos + ((blk << BLOCK_SHIFT) - start);
            emit_bit_runs(empty, blk_pos, out);
          }
        }
      }
    }
    let e_bit = ((end - 1) & BLOCK_MASK) + 1;
    let hi_mask = bit_mask(0, e_bit);
    let hi_empty = !block_any(last_blk) & hi_mask;
    if hi_empty != 0 {
      let blk_pos = base_pos + ((last_blk << BLOCK_SHIFT) - start);
      emit_bit_runs(hi_empty, blk_pos, out);
    }
  }

  fn literal_state_at(self, lit: &GenericLiteral, pos: usize) -> Option<u8> {
    let base = (pos >> BLOCK_SHIFT) * lit.n_states;
    let bit = 1_u64 << (pos & BLOCK_MASK);
    for s in 0..lit.n_states {
      if (lit.masks[base + s] & bit) != 0 {
        return u8::try_from(s).ok();
      }
    }
    None
  }

  fn literal_extract_block(self, lit: &GenericLiteral, src_offset: usize, len: usize) -> Box<[u64]> {
    let n = lit.n_states;
    let mut out = vec![0_u64; n].into_boxed_slice();
    if len == 0 {
      return out;
    }
    let src_blk = src_offset >> BLOCK_SHIFT;
    let src_bit = src_offset & BLOCK_MASK;
    let lo_base = src_blk * n;
    if src_bit + len > BLOCK_LEN {
      let hi_base = (src_blk + 1) * n;
      for s in 0..n {
        out[s] = extract_bits(lit.masks[lo_base + s], lit.masks[hi_base + s], src_bit, len);
      }
    } else {
      let mask = low_bits_mask(len);
      for s in 0..n {
        out[s] = (lit.masks[lo_base + s] >> src_bit) & mask;
      }
    }
    out
  }

  fn literal_copy_into_leaf(
    self,
    lit: &GenericLiteral,
    src_offset: usize,
    dst_bit: usize,
    len: usize,
    leaf: &mut Box<[u64]>,
  ) {
    if len == 0 {
      return;
    }
    let extracted = self.literal_extract_block(lit, src_offset, len);
    let clear = !(low_bits_mask(len) << dst_bit);
    for (dst, &src) in leaf.iter_mut().zip(extracted.iter()) {
      *dst = (*dst & clear) | (src << dst_bit);
    }
  }
}

// ---------------------------------------------------------------------------
// Compact arena of persistent balanced binary tree nodes
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum TreeNode<R: Repr> {
  Empty,
  Fill(u8),
  LiteralSlice { lit: LitId, offset: u32 },
  Leaf(LeafId),
  Branch {
    left: NodeId,
    right: NodeId,
    totals: R::StoredCounts,
  },
}

#[derive(Clone, Debug)]
struct Arena<R: Repr> {
  nodes: Vec<TreeNode<R>>,
  leaves: Vec<R::LeafMasks>,
  literals: Vec<R::Literal>,
}

impl<R: Repr> Arena<R> {
  fn new() -> Self {
    Self {
      nodes: vec![TreeNode::Empty],
      leaves: Vec::new(),
      literals: Vec::new(),
    }
  }

  #[inline]
  fn node(&self, id: NodeId) -> &TreeNode<R> {
    &self.nodes[usize::try_from(id.0).unwrap_or(0)]
  }

  #[inline]
  fn leaf(&self, id: LeafId) -> &R::LeafMasks {
    &self.leaves[usize::try_from(id.0).unwrap_or(0)]
  }

  #[inline]
  fn literal(&self, id: LitId) -> &R::Literal {
    &self.literals[usize::try_from(id.0).unwrap_or(0)]
  }

  #[inline]
  fn push_node(&mut self, node: TreeNode<R>) -> NodeId {
    let id = NodeId(checked_u32(self.nodes.len()));
    self.nodes.push(node);
    id
  }

  #[inline]
  fn push_leaf(&mut self, masks: R::LeafMasks) -> NodeId {
    let leaf_id = LeafId(checked_u32(self.leaves.len()));
    self.leaves.push(masks);
    self.push_node(TreeNode::Leaf(leaf_id))
  }

  #[inline]
  fn push_literal(&mut self, lit: R::Literal) -> LitId {
    let id = LitId(checked_u32(self.literals.len()));
    self.literals.push(lit);
    id
  }
}

#[derive(Clone, Copy, Debug)]
struct NodeVersions {
  states: Option<NodeId>,
  reference: Option<NodeId>,
  ancestral: NodeId,
}

impl NodeVersions {
  #[inline]
  fn get(self, mode: CompositionMode) -> Option<NodeId> {
    match mode {
      CompositionMode::States => self.states,
      CompositionMode::Reference => self.reference,
      CompositionMode::Ancestral => Some(self.ancestral),
    }
  }
}

enum EditKind<'a> {
  Clear,
  Point(u8),
  ShortSlice(&'a [AsciiChar]),
  LiteralSlice { lit: LitId, offset: usize },
}

struct EditOp<'a> {
  start: usize,
  end: usize,
  kind: EditKind<'a>,
}

#[derive(Clone, Debug)]
struct Snapshot<R: Repr> {
  repr: R,
  length: usize,
  n_blocks: usize,
  arena: Arena<R>,
  versions: NodeMap<NodeVersions>,
}

impl<R: Repr> Snapshot<R> {
  fn build(
    repr: R,
    partition: &PartitionMarginalSparse,
    preorder: &[GraphNodeKey],
    parents: &NodeMap<(GraphNodeKey, GraphEdgeKey)>,
    sources_map: &NodeMap<Vec<((usize, usize), InsertionSource)>>,
    table: &AsciiTable<u8>,
    include_observed: bool,
  ) -> Result<Self, Report> {
    let length = partition.length;
    let n_blocks = length.div_ceil(BLOCK_LEN);
    let mut arena = Arena::new();
    if length == 0 {
      let mut versions = NodeMap::new();
      for &key in preorder {
        versions.insert(
          key,
          NodeVersions {
            states: Some(EMPTY_NODE),
            reference: Some(EMPTY_NODE),
            ancestral: EMPTY_NODE,
          },
        );
      }
      return Ok(Self {
        repr,
        length,
        n_blocks,
        arena,
        versions,
      });
    }

    let root_lit = arena.push_literal(repr.build_literal(&partition.root_sequence().as_slice()[..length], table)?);
    let root_node = arena.push_node(TreeNode::LiteralSlice {
      lit: root_lit,
      offset: 0,
    });
    let needs_eligible = compute_needs_eligible(preorder, parents, sources_map);
    let mut elig_arena = EligibilityArena::new();
    let mut builder = SnapshotBuilder {
      repr,
      length,
      n_blocks,
      table,
      arena,
      literals: BTreeMap::new(),
      elig_arena: &mut elig_arena,
    };
    let mut versions: NodeMap<NodeVersions> = NodeMap::new();
    let mut eligible: NodeMap<EligId> = NodeMap::new();

    for &key in preorder {
      let node_sources = sources_map.get(key).map(Vec::as_slice);
      let node_needs_elig = needs_eligible.contains_key(key);
      let node_versions = match parents.get(key) {
        None => {
          let ancestral = match node_sources {
            Some(sources) => builder.overlay_sources(root_node, sources, ELIG_ALL, partition)?,
            None => root_node,
          };
          if node_needs_elig {
            eligible.insert(key, ELIG_ALL);
          }
          NodeVersions {
            states: Some(root_node),
            reference: Some(root_node),
            ancestral,
          }
        },
        Some(&(parent, edge)) => {
          let parent_v = versions[&parent];
          let edge_obs = &partition.obs_edges()[&edge];
          let unknown = &partition.obs_nodes()[&key].ranges.unknown;
          let (built, child_elig) = builder.build_child(
            parent_v,
            edge,
            edge_obs,
            unknown,
            node_sources,
            node_needs_elig.then(|| eligible[&parent]),
            partition,
            include_observed,
          )?;
          if let Some(elig) = child_elig {
            eligible.insert(key, elig);
          }
          built
        },
      };
      versions.insert(key, node_versions);
    }

    Ok(Self {
      repr,
      length,
      n_blocks,
      arena: builder.arena,
      versions,
    })
  }

  fn supports_observed_at(&self, key: GraphNodeKey) -> bool {
    match self.versions.get(key) {
      None => true,
      Some(v) => v.states.is_some() && v.reference.is_some(),
    }
  }

  fn state_at(&self, key: GraphNodeKey, mode: CompositionMode, pos: usize) -> Result<Option<u8>, Report> {
    let Some(versions) = self.versions.get(key) else {
      return Ok(None);
    };
    let root = versions
      .get(mode)
      .ok_or_else(|| make_internal_report!("CompositionIndex does not hold {:?} mode for node {key}", mode))?;
    Ok(query_point(self.repr, &self.arena, root, 0, self.n_blocks, pos))
  }

  fn ancestral_non_canonical_ranges(&self, key: GraphNodeKey, ranges: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let Some(versions) = self.versions.get(key) else {
      return ranges.to_vec();
    };
    self.non_canonical_from_root(versions.ancestral, ranges)
  }

  #[cfg(test)]
  fn non_canonical_ranges(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
  ) -> Result<Vec<(usize, usize)>, Report> {
    let Some(versions) = self.versions.get(key) else {
      return Ok(ranges.to_vec());
    };
    let root = versions
      .get(mode)
      .ok_or_else(|| make_internal_report!("CompositionIndex does not hold {:?} mode for node {key}", mode))?;
    Ok(self.non_canonical_from_root(root, ranges))
  }

  fn non_canonical_from_root(&self, root: NodeId, ranges: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    if self.length > 0 {
      collect_non_canonical_node(
        self.repr,
        &self.arena,
        root,
        0,
        self.n_blocks,
        self.length,
        ranges,
        &mut out,
      );
    }
    for &(start, end) in ranges {
      if end > self.length {
        push_coalesced(&mut out, start.max(self.length), end);
      }
    }
    out
  }

  fn for_each_ancestral_point(
    &self,
    key: GraphNodeKey,
    points: &[usize],
    canonical: &[AsciiChar],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) {
    let Some(versions) = self.versions.get(key) else {
      for &pos in points {
        visit(pos, None);
      }
      return;
    };
    self.for_each_point_from_root(versions.ancestral, points, canonical, visit);
  }

  #[cfg(test)]
  fn for_each_point_state(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    points: &[usize],
    canonical: &[AsciiChar],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) -> Result<(), Report> {
    let Some(versions) = self.versions.get(key) else {
      for &pos in points {
        visit(pos, None);
      }
      return Ok(());
    };
    let root = versions
      .get(mode)
      .ok_or_else(|| make_internal_report!("CompositionIndex does not hold {:?} mode for node {key}", mode))?;
    self.for_each_point_from_root(root, points, canonical, visit);
    Ok(())
  }

  fn for_each_point_from_root(
    &self,
    root: NodeId,
    points: &[usize],
    canonical: &[AsciiChar],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) {
    let in_bounds = points.partition_point(|&pos| pos < self.length);
    if in_bounds > 0 {
      visit_points_node(
        self.repr,
        &self.arena,
        root,
        0,
        self.n_blocks,
        &points[..in_bounds],
        canonical,
        visit,
      );
    }
    for &pos in &points[in_bounds..] {
      visit(pos, None);
    }
  }

  fn for_each_ancestral_range(
    &self,
    key: GraphNodeKey,
    ranges: &[(usize, usize)],
    canonical: &[AsciiChar],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) {
    let Some(versions) = self.versions.get(key) else {
      for &(start, end) in ranges {
        for pos in start..end {
          visit(pos, None);
        }
      }
      return;
    };
    self.for_each_range_from_root(versions.ancestral, ranges, canonical, visit);
  }

  #[cfg(test)]
  fn for_each_range_state(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    canonical: &[AsciiChar],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) -> Result<(), Report> {
    let Some(versions) = self.versions.get(key) else {
      for &(start, end) in ranges {
        for pos in start..end {
          visit(pos, None);
        }
      }
      return Ok(());
    };
    let root = versions
      .get(mode)
      .ok_or_else(|| make_internal_report!("CompositionIndex does not hold {:?} mode for node {key}", mode))?;
    self.for_each_range_from_root(root, ranges, canonical, visit);
    Ok(())
  }

  fn for_each_range_from_root(
    &self,
    root: NodeId,
    ranges: &[(usize, usize)],
    canonical: &[AsciiChar],
    visit: &mut dyn FnMut(usize, Option<AsciiChar>),
  ) {
    if self.length > 0 {
      visit_ranges_node(
        self.repr,
        &self.arena,
        root,
        0,
        self.n_blocks,
        self.length,
        ranges,
        canonical,
        visit,
      );
    }
    for &(start, end) in ranges {
      if end > self.length {
        for pos in start.max(self.length)..end {
          visit(pos, None);
        }
      }
    }
  }

  fn count(
    &self,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
    let n = self.repr.n_states();
    let Some(versions) = self.versions.get(key) else {
      return Ok(smallvec![0; n]);
    };
    let root = versions
      .get(mode)
      .ok_or_else(|| make_internal_report!("CompositionIndex does not hold {:?} mode for node {key}", mode))?;
    let mut acc: SmallVec<[u32; 24]> = smallvec![0; n];
    query_node(
      self.repr,
      &self.arena,
      root,
      0,
      self.n_blocks,
      self.length,
      ranges,
      listed,
      &mut acc,
    );
    Ok(acc.into_iter().map(|c| usize::try_from(c).unwrap_or(0)).collect())
  }

  #[cfg(test)]
  fn stats(&self) -> CompositionIndexStats {
    let mut seen_nodes: BTreeSet<u32> = BTreeSet::new();
    let mut seen_literals: BTreeSet<u32> = BTreeSet::new();
    let mut distinct_roots: BTreeSet<u32> = BTreeSet::new();
    let mut stats = CompositionIndexStats {
      partition_nodes: self.versions.len(),
      length: self.length,
      n_blocks: self.n_blocks,
      height: tree_height(self.n_blocks),
      ..CompositionIndexStats::default()
    };
    for versions in self.versions.values() {
      for handle in [versions.states, versions.reference, Some(versions.ancestral)]
        .into_iter()
        .flatten()
      {
        distinct_roots.insert(handle.0);
        walk_stats(
          self.repr,
          &self.arena,
          handle,
          &mut seen_nodes,
          &mut seen_literals,
          &mut stats,
        );
      }
    }
    stats.distinct_root_handles = distinct_roots.len();
    stats.total_estimated_bytes = stats.tree_node_bytes + stats.literal_bytes;
    stats
  }
}

struct SnapshotBuilder<'t, 'e, R: Repr> {
  repr: R,
  length: usize,
  n_blocks: usize,
  table: &'t AsciiTable<u8>,
  arena: Arena<R>,
  literals: BTreeMap<InsertionSource, LitId>,
  elig_arena: &'e mut EligibilityArena,
}

impl<R: Repr> SnapshotBuilder<'_, '_, R> {
  #[expect(clippy::too_many_arguments, reason = "builds node views for one child node")]
  fn build_child(
    &mut self,
    parent: NodeVersions,
    edge: GraphEdgeKey,
    edge_obs: &SparseEdgeObs,
    unknown: &[(usize, usize)],
    node_sources: Option<&[((usize, usize), InsertionSource)]>,
    parent_eligible: Option<EligId>,
    partition: &PartitionMarginalSparse,
    include_observed: bool,
  ) -> Result<(NodeVersions, Option<EligId>), Report> {
    let has_subs = !edge_obs.fitch_subs().is_empty();
    let has_indels = edge_obs.indels.iter().any(|indel| indel.range.0 < indel.range.1);
    let has_edits = has_subs || has_indels;
    let has_deletions = edge_obs
      .indels
      .iter()
      .any(|indel| indel.range.0 < indel.range.1 && indel.is_deletion());

    let (states, reference) = if include_observed {
      let parent_ref = parent.reference.unwrap_or(EMPTY_NODE);
      let parent_states = parent.states.unwrap_or(EMPTY_NODE);
      let reference = if has_edits {
        self.apply_edge_edits(parent_ref, edge, edge_obs, false)?
      } else {
        parent_ref
      };
      let states_after_edge = if parent_states == parent_ref {
        reference
      } else if has_edits {
        self.apply_edge_edits(parent_states, edge, edge_obs, false)?
      } else {
        parent_states
      };
      let states = if unknown.is_empty() {
        states_after_edge
      } else {
        self.apply_clear_ranges(states_after_edge, unknown)?
      };
      (Some(states), Some(reference))
    } else {
      (None, None)
    };

    let ancestral_after_edge = if !has_edits {
      parent.ancestral
    } else if !has_deletions
      && let Some(ref_id) = reference
      && parent.reference == Some(parent.ancestral)
    {
      ref_id
    } else {
      self.apply_edge_edits(parent.ancestral, edge, edge_obs, true)?
    };

    let (ancestral, child_eligible) = match parent_eligible {
      None => (ancestral_after_edge, None),
      Some(parent_elig) => {
        let child_elig = if has_edits {
          self.clear_eligibility(parent_elig, edge_obs)?
        } else {
          parent_elig
        };
        let ancestral = match node_sources {
          Some(sources) => self.overlay_sources(ancestral_after_edge, sources, child_elig, partition)?,
          None => ancestral_after_edge,
        };
        (ancestral, Some(child_elig))
      },
    };

    Ok((
      NodeVersions {
        states,
        reference,
        ancestral,
      },
      child_eligible,
    ))
  }

  fn literal_for(&mut self, source: InsertionSource, indel: &InDel) -> Result<LitId, Report> {
    if let Some(&existing) = self.literals.get(&source) {
      return Ok(existing);
    }
    let lit = self.repr.build_literal(indel.seq.as_slice(), self.table)?;
    let id = self.arena.push_literal(lit);
    self.literals.insert(source, id);
    Ok(id)
  }

  fn indel_edit_op<'a>(
    &mut self,
    source: InsertionSource,
    indel: &'a InDel,
    deletions_as_seq: bool,
  ) -> Result<Option<EditOp<'a>>, Report> {
    let (start, end) = indel.range;
    if start > end || end > self.length {
      return Err(make_internal_report!(
        "Indel range [{start}, {end}) is out of bounds for partition length {}",
        self.length
      ));
    }
    let len = end - start;
    if len == 0 {
      return Ok(None);
    }
    if indel.is_deletion() && !deletions_as_seq {
      return Ok(Some(EditOp {
        start,
        end,
        kind: EditKind::Clear,
      }));
    }
    if indel.seq.len() != len {
      return Err(make_internal_report!(
        "Indel sequence length {} does not match range length {len}",
        indel.seq.len()
      ));
    }
    let kind = if len <= SHORT_LITERAL_THRESHOLD {
      EditKind::ShortSlice(indel.seq.as_slice())
    } else {
      let lit = self.literal_for(source, indel)?;
      EditKind::LiteralSlice { lit, offset: 0 }
    };
    Ok(Some(EditOp { start, end, kind }))
  }

  fn apply_edge_edits(
    &mut self,
    base: NodeId,
    edge: GraphEdgeKey,
    edge_obs: &SparseEdgeObs,
    deletions_as_seq: bool,
  ) -> Result<NodeId, Report> {
    let subs = sorted_subs(edge_obs.fitch_subs(), self.length)?;
    let indels = &edge_obs.indels;
    let indels_disjoint_sorted = indels
      .iter()
      .filter(|indel| indel.range.0 < indel.range.1)
      .is_sorted_by(|a, b| a.range.1 <= b.range.0);

    if indels_disjoint_sorted {
      let mut indel_ops: Vec<EditOp<'_>> = Vec::with_capacity(indels.len());
      for (idx, indel) in indels.iter().enumerate() {
        if let Some(op) = self.indel_edit_op((edge, idx), indel, deletions_as_seq)? {
          indel_ops.push(op);
        }
      }
      let ops = merge_subs_and_indels(&subs, indel_ops, self.table);
      return Ok(self.apply_ops(base, &ops));
    }

    let mut current = if subs.is_empty() {
      base
    } else {
      let sub_ops: Vec<EditOp<'_>> = subs
        .iter()
        .map(|&(pos, ch)| EditOp {
          start: pos,
          end: pos + 1,
          kind: EditKind::Point(self.table[ch]),
        })
        .collect();
      self.apply_ops(base, &sub_ops)
    };
    for (idx, indel) in indels.iter().enumerate() {
      if let Some(op) = self.indel_edit_op((edge, idx), indel, deletions_as_seq)? {
        current = self.apply_ops(current, &[op]);
      }
    }
    Ok(current)
  }

  fn apply_clear_ranges(&mut self, base: NodeId, ranges: &[(usize, usize)]) -> Result<NodeId, Report> {
    for &(start, end) in ranges {
      if end > self.length {
        return Err(make_internal_report!(
          "Unknown mask [{start}, {end}) exceeds partition length {}",
          self.length
        ));
      }
    }
    let is_clean = ranges.iter().all(|&(start, end)| start < end) && ranges.is_sorted_by(|a, b| a.1 <= b.0);
    let owned;
    let normalized = if is_clean {
      ranges
    } else {
      owned = range_union(&[ranges.iter().copied().filter(|&(s, e)| s < e).collect()]);
      &owned
    };
    if normalized.is_empty() {
      return Ok(base);
    }
    let ops: Vec<EditOp<'_>> = normalized
      .iter()
      .map(|&(start, end)| EditOp {
        start,
        end,
        kind: EditKind::Clear,
      })
      .collect();
    Ok(self.apply_ops(base, &ops))
  }

  fn clear_eligibility(&mut self, parent_elig: EligId, edge_obs: &SparseEdgeObs) -> Result<EligId, Report> {
    let mut covered: Vec<(usize, usize)> = Vec::with_capacity(edge_obs.fitch_subs().len() + edge_obs.indels.len());
    for sub in edge_obs.fitch_subs() {
      let pos = sub.pos();
      if pos >= self.length {
        return Err(make_internal_report!(
          "Substitution at {pos} exceeds partition length {}",
          self.length
        ));
      }
      covered.push((pos, pos + 1));
    }
    for indel in &edge_obs.indels {
      if indel.range.0 < indel.range.1 {
        if indel.range.1 > self.length {
          return Err(make_internal_report!(
            "Indel range {:?} exceeds partition length {}",
            indel.range,
            self.length
          ));
        }
        covered.push(indel.range);
      }
    }
    if covered.is_empty() {
      return Ok(parent_elig);
    }
    let ranges = range_union(&[covered]);
    Ok(clear_elig_node(
      self.elig_arena,
      parent_elig,
      0,
      self.n_blocks,
      self.length,
      &ranges,
    ))
  }

  fn overlay_sources(
    &mut self,
    base: NodeId,
    sources: &[((usize, usize), InsertionSource)],
    eligible: EligId,
    partition: &PartitionMarginalSparse,
  ) -> Result<NodeId, Report> {
    if sources.is_empty() || eligible == ELIG_NONE {
      return Ok(base);
    }
    let mut ops: Vec<EditOp<'_>> = Vec::new();
    let mut pieces: Vec<(usize, usize)> = Vec::new();
    for &((start, end), source) in sources {
      if start >= end {
        continue;
      }
      if end > self.length {
        return Err(make_internal_report!(
          "Insertion source range [{start}, {end}) exceeds partition length {}",
          self.length
        ));
      }
      pieces.clear();
      collect_eligible_pieces(
        self.elig_arena,
        eligible,
        0,
        self.n_blocks,
        self.length,
        (start, end),
        &mut pieces,
      );
      if pieces.is_empty() {
        continue;
      }
      let (edge, idx) = source;
      let indel = &partition.obs_edges()[&edge].indels[idx];
      if start < indel.range.0 || end > indel.range.1 || indel.seq.len() != indel.range.1 - indel.range.0 {
        return Err(make_internal_report!(
          "Insertion source range [{start}, {end}) is inconsistent with indel {:?}",
          indel.range
        ));
      }
      let use_short = indel.seq.len() <= SHORT_LITERAL_THRESHOLD;
      let lit = if use_short {
        None
      } else {
        Some(self.literal_for(source, indel)?)
      };
      for &(ps, pe) in &pieces {
        let offset = ps - indel.range.0;
        let kind = match lit {
          None => EditKind::ShortSlice(&indel.seq.as_slice()[offset..pe - indel.range.0]),
          Some(lit_id) => EditKind::LiteralSlice { lit: lit_id, offset },
        };
        ops.push(EditOp {
          start: ps,
          end: pe,
          kind,
        });
      }
    }
    if ops.is_empty() {
      return Ok(base);
    }
    Ok(self.apply_ops(base, &ops))
  }

  fn apply_ops(&mut self, root: NodeId, ops: &[EditOp<'_>]) -> NodeId {
    if ops.is_empty() || self.n_blocks == 0 {
      return root;
    }
    apply_ops_node(
      self.repr,
      &mut self.arena,
      root,
      0,
      self.n_blocks,
      self.length,
      ops,
      self.table,
    )
  }
}

fn sorted_subs(subs: &[Sub], length: usize) -> Result<Vec<(usize, AsciiChar)>, Report> {
  let mut out: Vec<(usize, AsciiChar)> = Vec::with_capacity(subs.len());
  for sub in subs {
    let pos = sub.pos();
    if pos >= length {
      return Err(make_internal_report!(
        "Substitution at {pos} exceeds partition length {length}"
      ));
    }
    out.push((pos, sub.qry()));
  }
  if !out.is_sorted_by_key(|&(pos, _)| pos) {
    out.sort_by_key(|&(pos, _)| pos);
  }
  if out.array_windows().any(|[a, b]| a.0 == b.0) {
    let mut deduped: Vec<(usize, AsciiChar)> = Vec::with_capacity(out.len());
    for entry in out {
      match deduped.last_mut() {
        Some(last) if last.0 == entry.0 => *last = entry,
        _ => deduped.push(entry),
      }
    }
    return Ok(deduped);
  }
  Ok(out)
}

fn merge_subs_and_indels<'a>(
  subs: &[(usize, AsciiChar)],
  indels: Vec<EditOp<'a>>,
  table: &AsciiTable<u8>,
) -> Vec<EditOp<'a>> {
  let mut ops = Vec::with_capacity(subs.len() + indels.len());
  let mut sub_idx = 0;
  for indel in indels {
    while sub_idx < subs.len() && subs[sub_idx].0 < indel.start {
      let (pos, ch) = subs[sub_idx];
      ops.push(EditOp {
        start: pos,
        end: pos + 1,
        kind: EditKind::Point(table[ch]),
      });
      sub_idx += 1;
    }
    while sub_idx < subs.len() && subs[sub_idx].0 < indel.end {
      sub_idx += 1;
    }
    ops.push(indel);
  }
  while sub_idx < subs.len() {
    let (pos, ch) = subs[sub_idx];
    ops.push(EditOp {
      start: pos,
      end: pos + 1,
      kind: EditKind::Point(table[ch]),
    });
    sub_idx += 1;
  }
  ops
}

fn compute_needs_eligible(
  preorder: &[GraphNodeKey],
  parents: &NodeMap<(GraphNodeKey, GraphEdgeKey)>,
  sources: &NodeMap<Vec<((usize, usize), InsertionSource)>>,
) -> NodeMap<()> {
  let mut needs = NodeMap::new();
  if sources.is_empty() {
    return needs;
  }
  for &key in preorder.iter().rev() {
    if sources.contains_key(key) {
      needs.insert(key, ());
    }
    if needs.contains_key(key)
      && let Some(&(parent, _)) = parents.get(key)
    {
      needs.insert(parent, ());
    }
  }
  needs
}

#[expect(clippy::too_many_arguments, reason = "recursive persistent tree update")]
fn apply_ops_node<R: Repr>(
  repr: R,
  arena: &mut Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  ops: &[EditOp<'_>],
  table: &AsciiTable<u8>,
) -> NodeId {
  if ops.is_empty() {
    return node_id;
  }
  let lo_pos = lo_block << BLOCK_SHIFT;
  let hi_pos = (hi_block << BLOCK_SHIFT).min(seq_len);

  if ops.len() == 1 && ops[0].start <= lo_pos && hi_pos <= ops[0].end {
    match &ops[0].kind {
      EditKind::Clear => return EMPTY_NODE,
      EditKind::LiteralSlice { lit, offset } => {
        let new_offset = checked_u32(offset + (lo_pos - ops[0].start));
        if matches!(
          arena.node(node_id),
          TreeNode::LiteralSlice { lit: cur_lit, offset: cur_off } if *cur_lit == *lit && *cur_off == new_offset
        ) {
          return node_id;
        }
        return arena.push_node(TreeNode::LiteralSlice {
          lit: *lit,
          offset: new_offset,
        });
      },
      EditKind::Point(state) => {
        if usize::from(*state) >= repr.n_states() {
          return EMPTY_NODE;
        }
        if matches!(arena.node(node_id), TreeNode::Fill(cur) if *cur == *state) {
          return node_id;
        }
        return arena.push_node(TreeNode::Fill(*state));
      },
      EditKind::ShortSlice(_) => {},
    }
  }

  if hi_block - lo_block == 1 {
    let width = hi_pos - lo_pos;
    let old_masks = materialize_leaf(repr, arena, node_id, width);
    let mut masks = old_masks.clone();
    for op in ops {
      let s = op.start.max(lo_pos);
      let e = op.end.min(hi_pos);
      if s >= e {
        continue;
      }
      let dst_start = s - lo_pos;
      let dst_end = e - lo_pos;
      let len = dst_end - dst_start;
      match &op.kind {
        EditKind::Clear => {
          repr.leaf_clear_mask(&mut masks, bit_mask(dst_start, dst_end));
        },
        EditKind::Point(state) => {
          let bit = 1_u64 << dst_start;
          repr.leaf_clear_mask(&mut masks, bit);
          if usize::from(*state) < repr.n_states() {
            repr.leaf_or_state_mask(&mut masks, *state, bit);
          }
        },
        EditKind::ShortSlice(slice) => {
          repr.leaf_clear_mask(&mut masks, bit_mask(dst_start, dst_end));
          let src_start = s - op.start;
          for (i, &ch) in slice[src_start..src_start + len].iter().enumerate() {
            let state = table[ch];
            if usize::from(state) < repr.n_states() {
              repr.leaf_or_state_mask(&mut masks, state, 1_u64 << (dst_start + i));
            }
          }
        },
        EditKind::LiteralSlice { lit, offset } => {
          let literal = arena.literal(*lit);
          repr.literal_copy_into_leaf(literal, offset + (s - op.start), dst_start, len, &mut masks);
        },
      }
    }
    if masks == old_masks {
      return node_id;
    }
    if repr.leaf_is_empty(&masks) {
      return EMPTY_NODE;
    }
    return arena.push_leaf(masks);
  }

  let mid_block = lo_block + ((hi_block - lo_block) >> 1);
  let mid_pos = mid_block << BLOCK_SHIFT;
  let was_branch = matches!(arena.node(node_id), TreeNode::Branch { .. });
  let (old_left, old_right) = split_children(arena, node_id, lo_block, mid_block);

  let left_end = ops.partition_point(|op| op.start < mid_pos);
  let right_start = ops.partition_point(|op| op.end <= mid_pos);
  let left_ops = &ops[..left_end];
  let right_ops = &ops[right_start..];

  let new_left = apply_ops_node(repr, arena, old_left, lo_block, mid_block, seq_len, left_ops, table);
  let new_right = apply_ops_node(repr, arena, old_right, mid_block, hi_block, seq_len, right_ops, table);

  if was_branch && new_left == old_left && new_right == old_right {
    return node_id;
  }
  make_branch(repr, arena, new_left, new_right, lo_block, mid_block, hi_block, seq_len)
}

fn materialize_leaf<R: Repr>(repr: R, arena: &Arena<R>, node_id: NodeId, width: usize) -> R::LeafMasks {
  match arena.node(node_id) {
    TreeNode::Empty | TreeNode::Branch { .. } => repr.zero_leaf(),
    TreeNode::Fill(state) => repr.fill_leaf(*state, width),
    TreeNode::LiteralSlice { lit, offset } => {
      repr.literal_extract_block(arena.literal(*lit), usize::try_from(*offset).unwrap_or(0), width)
    },
    TreeNode::Leaf(leaf_id) => arena.leaf(*leaf_id).clone(),
  }
}

fn split_children<R: Repr>(arena: &mut Arena<R>, node_id: NodeId, lo_block: usize, mid_block: usize) -> (NodeId, NodeId) {
  match arena.node(node_id) {
    TreeNode::Branch { left, right, .. } => (*left, *right),
    TreeNode::Empty | TreeNode::Leaf(_) => (EMPTY_NODE, EMPTY_NODE),
    TreeNode::Fill(_) => (node_id, node_id),
    TreeNode::LiteralSlice { lit, offset } => {
      let lit = *lit;
      let right_offset = *offset + checked_u32((mid_block - lo_block) << BLOCK_SHIFT);
      let right = arena.push_node(TreeNode::LiteralSlice {
        lit,
        offset: right_offset,
      });
      (node_id, right)
    },
  }
}

#[expect(clippy::too_many_arguments, reason = "constructs and coalesces a persistent branch node")]
fn make_branch<R: Repr>(
  repr: R,
  arena: &mut Arena<R>,
  left: NodeId,
  right: NodeId,
  lo_block: usize,
  mid_block: usize,
  hi_block: usize,
  seq_len: usize,
) -> NodeId {
  match (arena.node(left), arena.node(right)) {
    (TreeNode::Empty, TreeNode::Empty) => return EMPTY_NODE,
    (TreeNode::Fill(a), TreeNode::Fill(b)) if a == b => return left,
    (
      TreeNode::LiteralSlice { lit: l1, offset: o1 },
      TreeNode::LiteralSlice { lit: l2, offset: o2 },
    ) if l1 == l2 && *o1 + checked_u32((mid_block - lo_block) << BLOCK_SHIFT) == *o2 => {
      return left;
    },
    _ => {},
  }
  let mut left_totals: SmallVec<[u32; 24]> = smallvec![0; repr.n_states()];
  let mut right_totals: SmallVec<[u32; 24]> = smallvec![0; repr.n_states()];
  add_node_total(repr, arena, left, lo_block, mid_block, seq_len, &mut left_totals);
  add_node_total(repr, arena, right, mid_block, hi_block, seq_len, &mut right_totals);
  let totals = repr.add_stored_counts(&left_totals, &right_totals);
  arena.push_node(TreeNode::Branch { left, right, totals })
}

#[inline]
fn add_node_total<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  dst: &mut [u32],
) {
  let lo_pos = lo_block << BLOCK_SHIFT;
  let hi_pos = (hi_block << BLOCK_SHIFT).min(seq_len);
  match arena.node(node_id) {
    TreeNode::Empty => {},
    TreeNode::Fill(state) => {
      dst[usize::from(*state)] += checked_u32(hi_pos - lo_pos);
    },
    TreeNode::LiteralSlice { lit, offset } => {
      let off = usize::try_from(*offset).unwrap_or(0);
      repr.literal_count_range(arena.literal(*lit), off, off + (hi_pos - lo_pos), dst);
    },
    TreeNode::Leaf(leaf_id) => {
      repr.leaf_counts(arena.leaf(*leaf_id), u64::MAX, dst);
    },
    TreeNode::Branch { totals, .. } => {
      for (slot, &val) in dst.iter_mut().zip(totals.as_ref()) {
        *slot += val;
      }
    },
  }
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct QueryWorkCounters {
  pub(crate) branches_visited: usize,
  pub(crate) leaves_visited: usize,
  pub(crate) homogeneous_short_circuits: usize,
}

#[cfg(test)]
thread_local! {
  static QUERY_WORK_COUNTERS: std::cell::RefCell<Option<QueryWorkCounters>> = const { std::cell::RefCell::new(None) };
}

#[cfg(test)]
pub(crate) fn with_query_work_counters<T>(run: impl FnOnce() -> T) -> (T, QueryWorkCounters) {
  let prev = QUERY_WORK_COUNTERS.with(|c| c.borrow_mut().replace(QueryWorkCounters::default()));
  let out = run();
  let stats = QUERY_WORK_COUNTERS.with(|c| {
    let taken = c.borrow_mut().take().unwrap_or_default();
    *c.borrow_mut() = prev;
    taken
  });
  (out, stats)
}

#[cfg(test)]
#[inline]
fn record_query_work(update: impl FnOnce(&mut QueryWorkCounters)) {
  QUERY_WORK_COUNTERS.with(|c| {
    if let Some(stats) = c.borrow_mut().as_mut() {
      update(stats);
    }
  });
}

/// Splits a sorted, non-overlapping slice of `[start, end)` intervals at the midpoint of
/// `[lo_block, hi_block)`, returning `(mid_block, mid_pos, left_ranges, right_ranges)`.
/// Intervals crossing `mid_pos` appear in both child slices and are clipped against child bounds.
#[inline]
fn split_ranges_at_mid(
  ranges: &[(usize, usize)],
  lo_block: usize,
  hi_block: usize,
) -> (usize, usize, &[(usize, usize)], &[(usize, usize)]) {
  let mid_block = lo_block + ((hi_block - lo_block) >> 1);
  let mid_pos = mid_block << BLOCK_SHIFT;
  let left_end = ranges.partition_point(|&(s, _)| s < mid_pos);
  let right_start = ranges.partition_point(|&(_, e)| e <= mid_pos);
  (mid_block, mid_pos, &ranges[..left_end], &ranges[right_start..])
}

/// Invokes `f(s, e)` for every non-empty intersection of `ranges` with `[lo_pos, hi_pos)`.
#[inline]
fn for_each_clipped_range(ranges: &[(usize, usize)], lo_pos: usize, hi_pos: usize, mut f: impl FnMut(usize, usize)) {
  for &(rs, re) in ranges {
    let s = rs.max(lo_pos);
    let e = re.min(hi_pos);
    if s < e {
      f(s, e);
    }
  }
}

#[expect(clippy::too_many_arguments, reason = "recursive range-union query with exclusions")]
fn query_node<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  ranges: &[(usize, usize)],
  listed: &[usize],
  acc: &mut [u32],
) {
  if ranges.is_empty() {
    return;
  }
  let lo_pos = lo_block << BLOCK_SHIFT;
  let hi_pos = (hi_block << BLOCK_SHIFT).min(seq_len);

  if ranges.len() == 1 && ranges[0].0 <= lo_pos && hi_pos <= ranges[0].1 {
    #[cfg(test)]
    record_query_work(|w| w.homogeneous_short_circuits += 1);
    add_node_total(repr, arena, node_id, lo_block, hi_block, seq_len, acc);
    if !listed.is_empty() {
      subtract_points(repr, arena, node_id, lo_block, hi_block, listed, acc);
    }
    return;
  }

  match arena.node(node_id) {
    TreeNode::Empty => {},
    TreeNode::Fill(state) => {
      #[cfg(test)]
      record_query_work(|w| w.homogeneous_short_circuits += 1);
      let mut count = 0_usize;
      let mut l_idx = 0;
      for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
        count += e - s;
        while l_idx < listed.len() && listed[l_idx] < s {
          l_idx += 1;
        }
        let start_l = l_idx;
        while l_idx < listed.len() && listed[l_idx] < e {
          l_idx += 1;
        }
        count -= l_idx - start_l;
      });
      acc[usize::from(*state)] += checked_u32(count);
    },
    TreeNode::LiteralSlice { lit, offset } => {
      let literal = arena.literal(*lit);
      let off = usize::try_from(*offset).unwrap_or(0);
      let mut l_idx = 0;
      for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
        repr.literal_count_range(literal, off + (s - lo_pos), off + (e - lo_pos), acc);
        while l_idx < listed.len() && listed[l_idx] < s {
          l_idx += 1;
        }
        while l_idx < listed.len() && listed[l_idx] < e {
          if let Some(state) = repr.literal_state_at(literal, off + (listed[l_idx] - lo_pos)) {
            acc[usize::from(state)] -= 1;
          }
          l_idx += 1;
        }
      });
    },
    TreeNode::Leaf(leaf_id) => {
      #[cfg(test)]
      record_query_work(|w| w.leaves_visited += 1);
      let mut query_mask = 0_u64;
      for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
        query_mask |= bit_mask(s - lo_pos, e - lo_pos);
      });
      for &pos in listed {
        if pos >= lo_pos && pos < hi_pos {
          query_mask &= !(1_u64 << (pos - lo_pos));
        }
      }
      if query_mask != 0 {
        repr.leaf_counts(arena.leaf(*leaf_id), query_mask, acc);
      }
    },
    TreeNode::Branch { left, right, .. } => {
      #[cfg(test)]
      record_query_work(|w| w.branches_visited += 1);
      let (mid_block, mid_pos, left_ranges, right_ranges) = split_ranges_at_mid(ranges, lo_block, hi_block);
      let l_split = if listed.is_empty() {
        0
      } else {
        listed.partition_point(|&pos| pos < mid_pos)
      };

      if !left_ranges.is_empty() {
        let mut left_listed = &listed[..l_split];
        if !left_listed.is_empty() && left_ranges.len() < ranges.len() {
          left_listed = clip_listed(left_listed, left_ranges[0].0, left_ranges[left_ranges.len() - 1].1);
        }
        query_node(
          repr,
          arena,
          *left,
          lo_block,
          mid_block,
          seq_len,
          left_ranges,
          left_listed,
          acc,
        );
      }
      if !right_ranges.is_empty() {
        let mut right_listed = &listed[l_split..];
        if !right_listed.is_empty() && right_ranges.len() < ranges.len() {
          right_listed = clip_listed(right_listed, right_ranges[0].0, right_ranges[right_ranges.len() - 1].1);
        }
        query_node(
          repr,
          arena,
          *right,
          mid_block,
          hi_block,
          seq_len,
          right_ranges,
          right_listed,
          acc,
        );
      }
    },
  }
}

fn query_point<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  mut node_id: NodeId,
  mut lo_block: usize,
  mut hi_block: usize,
  pos: usize,
) -> Option<u8> {
  loop {
    let lo_pos = lo_block << BLOCK_SHIFT;
    match arena.node(node_id) {
      TreeNode::Empty => return None,
      TreeNode::Fill(state) => return Some(*state),
      TreeNode::LiteralSlice { lit, offset } => {
        let off = usize::try_from(*offset).unwrap_or(0);
        return repr.literal_state_at(arena.literal(*lit), off + (pos - lo_pos));
      },
      TreeNode::Leaf(leaf_id) => return repr.leaf_state_at(arena.leaf(*leaf_id), pos - lo_pos),
      TreeNode::Branch { left, right, .. } => {
        let mid_block = lo_block + ((hi_block - lo_block) >> 1);
        let mid_pos = mid_block << BLOCK_SHIFT;
        if pos < mid_pos {
          node_id = *left;
          hi_block = mid_block;
        } else {
          node_id = *right;
          lo_block = mid_block;
        }
      },
    }
  }
}

#[inline]
fn clip_listed(listed: &[usize], low: usize, high: usize) -> &[usize] {
  let first = listed.partition_point(|&pos| pos < low);
  let last = first + listed[first..].partition_point(|&pos| pos < high);
  &listed[first..last]
}

fn subtract_points<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  listed: &[usize],
  acc: &mut [u32],
) {
  debug_assert!(!listed.is_empty());
  let lo_pos = lo_block << BLOCK_SHIFT;
  match arena.node(node_id) {
    TreeNode::Empty => {},
    TreeNode::Fill(state) => {
      acc[usize::from(*state)] -= checked_u32(listed.len());
    },
    TreeNode::LiteralSlice { lit, offset } => {
      let literal = arena.literal(*lit);
      let off = usize::try_from(*offset).unwrap_or(0);
      for &pos in listed {
        if let Some(state) = repr.literal_state_at(literal, off + (pos - lo_pos)) {
          acc[usize::from(state)] -= 1;
        }
      }
    },
    TreeNode::Leaf(leaf_id) => {
      let mut mask = 0_u64;
      for &pos in listed {
        mask |= 1_u64 << (pos - lo_pos);
      }
      let mut sub: SmallVec<[u32; 24]> = smallvec![0; repr.n_states()];
      repr.leaf_counts(arena.leaf(*leaf_id), mask, &mut sub);
      for (slot, val) in acc.iter_mut().zip(sub) {
        *slot -= val;
      }
    },
    TreeNode::Branch { left, right, .. } => {
      let mid_block = lo_block + ((hi_block - lo_block) >> 1);
      let mid_pos = mid_block << BLOCK_SHIFT;
      let split = listed.partition_point(|&pos| pos < mid_pos);
      if split > 0 {
        subtract_points(repr, arena, *left, lo_block, mid_block, &listed[..split], acc);
      }
      if split < listed.len() {
        subtract_points(repr, arena, *right, mid_block, hi_block, &listed[split..], acc);
      }
    },
  }
}

#[cfg(test)]
fn tree_height(n_blocks: usize) -> usize {
  if n_blocks <= 1 {
    return n_blocks;
  }
  let mut height = 1;
  let mut span = n_blocks;
  while span > 1 {
    span = span.div_ceil(2);
    height += 1;
  }
  height
}

#[cfg(test)]
fn walk_stats<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  seen_nodes: &mut BTreeSet<u32>,
  seen_literals: &mut BTreeSet<u32>,
  stats: &mut CompositionIndexStats,
) {
  if !seen_nodes.insert(node_id.0) {
    return;
  }
  stats.tree_node_bytes += size_of::<TreeNode<R>>();
  match arena.node(node_id) {
    TreeNode::Empty => stats.unique_empties += 1,
    TreeNode::Fill(_) => stats.unique_fills += 1,
    TreeNode::LiteralSlice { lit, .. } => {
      stats.unique_literal_slices += 1;
      if seen_literals.insert(lit.0) {
        stats.unique_literals += 1;
        stats.literal_bytes += repr.literal_bytes(arena.literal(*lit));
      }
    },
    TreeNode::Leaf(_) => {
      stats.unique_leaves += 1;
      stats.tree_node_bytes += size_of::<R::LeafMasks>() + repr.leaf_heap_bytes();
    },
    TreeNode::Branch { left, right, .. } => {
      stats.unique_branches += 1;
      stats.tree_node_bytes += repr.branch_heap_bytes();
      walk_stats(repr, arena, *left, seen_nodes, seen_literals, stats);
      walk_stats(repr, arena, *right, seen_nodes, seen_literals, stats);
    },
  }
}

// ---------------------------------------------------------------------------
// Compact arena for 1-bit eligibility trees (Ancestral root-fallback)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct EligId(u32);

const ELIG_ALL: EligId = EligId(0);
const ELIG_NONE: EligId = EligId(1);

#[derive(Debug)]
enum EligibilityNode {
  All,
  None,
  Leaf(u64),
  Branch { left: EligId, right: EligId },
}

struct EligibilityArena {
  nodes: Vec<EligibilityNode>,
}

impl EligibilityArena {
  fn new() -> Self {
    Self {
      nodes: vec![EligibilityNode::All, EligibilityNode::None],
    }
  }

  #[inline]
  fn node(&self, id: EligId) -> &EligibilityNode {
    &self.nodes[usize::try_from(id.0).unwrap_or(0)]
  }

  #[inline]
  fn push(&mut self, node: EligibilityNode) -> EligId {
    let id = EligId(checked_u32(self.nodes.len()));
    self.nodes.push(node);
    id
  }
}

fn clear_elig_node(
  arena: &mut EligibilityArena,
  node_id: EligId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  ranges: &[(usize, usize)],
) -> EligId {
  if ranges.is_empty() || node_id == ELIG_NONE {
    return node_id;
  }
  let lo_pos = lo_block << BLOCK_SHIFT;
  let hi_pos = (hi_block << BLOCK_SHIFT).min(seq_len);
  if ranges.len() == 1 && ranges[0].0 <= lo_pos && hi_pos <= ranges[0].1 {
    return ELIG_NONE;
  }
  if hi_block - lo_block == 1 {
    let width = hi_pos - lo_pos;
    let full = low_bits_mask(width);
    let old_mask = match arena.node(node_id) {
      EligibilityNode::All => full,
      EligibilityNode::None | EligibilityNode::Branch { .. } => 0,
      EligibilityNode::Leaf(mask) => *mask,
    };
    let mut mask = old_mask;
    for &(rs, re) in ranges {
      let s = rs.max(lo_pos);
      let e = re.min(hi_pos);
      if s < e {
        mask &= !bit_mask(s - lo_pos, e - lo_pos);
      }
    }
    if mask == old_mask {
      return node_id;
    }
    if mask == 0 {
      return ELIG_NONE;
    }
    return arena.push(EligibilityNode::Leaf(mask));
  }

  let (mid_block, _, left_ranges, right_ranges) = split_ranges_at_mid(ranges, lo_block, hi_block);
  let (was_branch, old_left, old_right) = match arena.node(node_id) {
    EligibilityNode::All => (false, ELIG_ALL, ELIG_ALL),
    EligibilityNode::None | EligibilityNode::Leaf(_) => (false, ELIG_NONE, ELIG_NONE),
    EligibilityNode::Branch { left, right } => (true, *left, *right),
  };

  let new_left = clear_elig_node(arena, old_left, lo_block, mid_block, seq_len, left_ranges);
  let new_right = clear_elig_node(arena, old_right, mid_block, hi_block, seq_len, right_ranges);
  if was_branch && new_left == old_left && new_right == old_right {
    return node_id;
  }
  if new_left == ELIG_ALL && new_right == ELIG_ALL {
    return ELIG_ALL;
  }
  if new_left == ELIG_NONE && new_right == ELIG_NONE {
    return ELIG_NONE;
  }
  arena.push(EligibilityNode::Branch {
    left: new_left,
    right: new_right,
  })
}

fn push_coalesced(out: &mut Vec<(usize, usize)>, start: usize, end: usize) {
  if start >= end {
    return;
  }
  match out.last_mut() {
    Some(last) if last.1 == start => last.1 = end,
    _ => out.push((start, end)),
  }
}

fn emit_bit_runs(mut bits: u64, base_pos: usize, out: &mut Vec<(usize, usize)>) {
  while bits != 0 {
    let run_start = usize::try_from(bits.trailing_zeros()).unwrap_or(0);
    let shifted = bits >> run_start;
    let run_len = usize::try_from(shifted.trailing_ones()).unwrap_or(0);
    push_coalesced(out, base_pos + run_start, base_pos + run_start + run_len);
    bits &= !bit_mask(run_start, run_start + run_len);
  }
}

fn normalize_ranges_for_query(ranges: &[(usize, usize)]) -> std::borrow::Cow<'_, [(usize, usize)]> {
  let is_clean = ranges.iter().all(|&(start, end)| start < end) && ranges.is_sorted_by(|a, b| a.1 < b.0);
  if is_clean {
    return std::borrow::Cow::Borrowed(ranges);
  }
  let valid: Vec<(usize, usize)> = ranges.iter().copied().filter(|&(start, end)| start < end).collect();
  if valid.is_empty() {
    return std::borrow::Cow::Owned(Vec::new());
  }
  std::borrow::Cow::Owned(range_union(&[valid]))
}

/// Shared monomorphized range-descent visitor for operations over `TreeNode<R>` without point exclusions.
trait RangeDescentVisitor<R: Repr> {
  fn on_empty(&mut self, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]);
  fn on_fill(&mut self, state: u8, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]);
  fn on_literal(&mut self, repr: R, literal: &R::Literal, offset: usize, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]);
  fn on_leaf(&mut self, repr: R, leaf: &R::LeafMasks, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]);
  /// Called before descending into a `Branch`. Returning `true` short-circuits descent.
  fn on_branch_totals(&mut self, _totals: &[u32], _lo_pos: usize, _hi_pos: usize, _ranges: &[(usize, usize)]) -> bool {
    false
  }
}

#[expect(clippy::too_many_arguments, reason = "shared recursive range descent over persistent tree")]
fn descend_ranges<R: Repr, V: RangeDescentVisitor<R>>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  ranges: &[(usize, usize)],
  visitor: &mut V,
) {
  if ranges.is_empty() {
    return;
  }
  let lo_pos = lo_block << BLOCK_SHIFT;
  let hi_pos = (hi_block << BLOCK_SHIFT).min(seq_len);
  match arena.node(node_id) {
    TreeNode::Empty => {
      #[cfg(test)]
      record_query_work(|w| w.homogeneous_short_circuits += 1);
      visitor.on_empty(lo_pos, hi_pos, ranges);
    },
    TreeNode::Fill(state) => {
      #[cfg(test)]
      record_query_work(|w| w.homogeneous_short_circuits += 1);
      visitor.on_fill(*state, lo_pos, hi_pos, ranges);
    },
    TreeNode::LiteralSlice { lit, offset } => {
      let off = usize::try_from(*offset).unwrap_or(0);
      visitor.on_literal(repr, arena.literal(*lit), off, lo_pos, hi_pos, ranges);
    },
    TreeNode::Leaf(leaf_id) => {
      #[cfg(test)]
      record_query_work(|w| w.leaves_visited += 1);
      visitor.on_leaf(repr, arena.leaf(*leaf_id), lo_pos, hi_pos, ranges);
    },
    TreeNode::Branch { left, right, totals } => {
      if visitor.on_branch_totals(totals.as_ref(), lo_pos, hi_pos, ranges) {
        #[cfg(test)]
        record_query_work(|w| w.homogeneous_short_circuits += 1);
        return;
      }
      #[cfg(test)]
      record_query_work(|w| w.branches_visited += 1);
      let (mid_block, _, left_ranges, right_ranges) = split_ranges_at_mid(ranges, lo_block, hi_block);
      if !left_ranges.is_empty() {
        descend_ranges(repr, arena, *left, lo_block, mid_block, seq_len, left_ranges, visitor);
      }
      if !right_ranges.is_empty() {
        descend_ranges(repr, arena, *right, mid_block, hi_block, seq_len, right_ranges, visitor);
      }
    },
  }
}

struct NonCanonicalVisitor<'a> {
  out: &'a mut Vec<(usize, usize)>,
}

impl<R: Repr> RangeDescentVisitor<R> for NonCanonicalVisitor<'_> {
  fn on_empty(&mut self, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) {
    for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| push_coalesced(self.out, s, e));
  }

  fn on_fill(&mut self, _state: u8, _lo_pos: usize, _hi_pos: usize, _ranges: &[(usize, usize)]) {}

  fn on_literal(&mut self, repr: R, literal: &R::Literal, offset: usize, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) {
    for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
      repr.literal_non_canonical_ranges(literal, offset + (s - lo_pos), offset + (e - lo_pos), s, self.out);
    });
  }

  fn on_leaf(&mut self, repr: R, leaf: &R::LeafMasks, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) {
    let mut qmask = 0_u64;
    for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
      qmask |= bit_mask(s - lo_pos, e - lo_pos);
    });
    let empty = !repr.leaf_any_mask(leaf) & qmask;
    if empty != 0 {
      emit_bit_runs(empty, lo_pos, self.out);
    }
  }

  fn on_branch_totals(&mut self, totals: &[u32], lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) -> bool {
    let total_canonical: u32 = totals.iter().copied().sum();
    let span = checked_u32(hi_pos - lo_pos);
    if total_canonical == span {
      return true;
    }
    if total_canonical == 0 {
      for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| push_coalesced(self.out, s, e));
      return true;
    }
    false
  }
}

#[expect(clippy::too_many_arguments, reason = "recursive non-canonical range collection")]
fn collect_non_canonical_node<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  ranges: &[(usize, usize)],
  out: &mut Vec<(usize, usize)>,
) {
  let mut visitor = NonCanonicalVisitor { out };
  descend_ranges(repr, arena, node_id, lo_block, hi_block, seq_len, ranges, &mut visitor);
}

#[expect(clippy::too_many_arguments, reason = "recursive sorted point state traversal")]
fn visit_points_node<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  points: &[usize],
  canonical: &[AsciiChar],
  visit: &mut dyn FnMut(usize, Option<AsciiChar>),
) {
  debug_assert!(!points.is_empty());
  let lo_pos = lo_block << BLOCK_SHIFT;
  match arena.node(node_id) {
    TreeNode::Empty => {
      for &pos in points {
        visit(pos, None);
      }
    },
    TreeNode::Fill(state) => {
      let ch = canonical[usize::from(*state)];
      for &pos in points {
        visit(pos, Some(ch));
      }
    },
    TreeNode::LiteralSlice { lit, offset } => {
      let literal = arena.literal(*lit);
      let off = usize::try_from(*offset).unwrap_or(0);
      for &pos in points {
        let ch = repr
          .literal_state_at(literal, off + (pos - lo_pos))
          .map(|s| canonical[usize::from(s)]);
        visit(pos, ch);
      }
    },
    TreeNode::Leaf(leaf_id) => {
      #[cfg(test)]
      record_query_work(|w| w.leaves_visited += 1);
      let leaf = arena.leaf(*leaf_id);
      for &pos in points {
        let ch = repr
          .leaf_state_at(leaf, pos - lo_pos)
          .map(|s| canonical[usize::from(s)]);
        visit(pos, ch);
      }
    },
    TreeNode::Branch { left, right, .. } => {
      #[cfg(test)]
      record_query_work(|w| w.branches_visited += 1);
      let mid_block = lo_block + ((hi_block - lo_block) >> 1);
      let mid_pos = mid_block << BLOCK_SHIFT;
      let split = points.partition_point(|&pos| pos < mid_pos);
      if split > 0 {
        visit_points_node(repr, arena, *left, lo_block, mid_block, &points[..split], canonical, visit);
      }
      if split < points.len() {
        visit_points_node(
          repr,
          arena,
          *right,
          mid_block,
          hi_block,
          &points[split..],
          canonical,
          visit,
        );
      }
    },
  }
}

struct StateRangeVisitor<'a> {
  canonical: &'a [AsciiChar],
  visit: &'a mut dyn FnMut(usize, Option<AsciiChar>),
}

impl<R: Repr> RangeDescentVisitor<R> for StateRangeVisitor<'_> {
  fn on_empty(&mut self, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) {
    for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
      for pos in s..e {
        (self.visit)(pos, None);
      }
    });
  }

  fn on_fill(&mut self, state: u8, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) {
    let ch = self.canonical[usize::from(state)];
    for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
      for pos in s..e {
        (self.visit)(pos, Some(ch));
      }
    });
  }

  fn on_literal(&mut self, repr: R, literal: &R::Literal, offset: usize, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) {
    for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
      for pos in s..e {
        let ch = repr
          .literal_state_at(literal, offset + (pos - lo_pos))
          .map(|st| self.canonical[usize::from(st)]);
        (self.visit)(pos, ch);
      }
    });
  }

  fn on_leaf(&mut self, repr: R, leaf: &R::LeafMasks, lo_pos: usize, hi_pos: usize, ranges: &[(usize, usize)]) {
    for_each_clipped_range(ranges, lo_pos, hi_pos, |s, e| {
      for pos in s..e {
        let ch = repr
          .leaf_state_at(leaf, pos - lo_pos)
          .map(|st| self.canonical[usize::from(st)]);
        (self.visit)(pos, ch);
      }
    });
  }
}

#[expect(clippy::too_many_arguments, reason = "recursive range state traversal")]
fn visit_ranges_node<R: Repr>(
  repr: R,
  arena: &Arena<R>,
  node_id: NodeId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  ranges: &[(usize, usize)],
  canonical: &[AsciiChar],
  visit: &mut dyn FnMut(usize, Option<AsciiChar>),
) {
  let mut visitor = StateRangeVisitor { canonical, visit };
  descend_ranges(repr, arena, node_id, lo_block, hi_block, seq_len, ranges, &mut visitor);
}

fn collect_eligible_pieces(
  arena: &EligibilityArena,
  node_id: EligId,
  lo_block: usize,
  hi_block: usize,
  seq_len: usize,
  span: (usize, usize),
  out: &mut Vec<(usize, usize)>,
) {
  let lo_pos = lo_block << BLOCK_SHIFT;
  let hi_pos = (hi_block << BLOCK_SHIFT).min(seq_len);
  let s = span.0.max(lo_pos);
  let e = span.1.min(hi_pos);
  if s >= e {
    return;
  }
  match arena.node(node_id) {
    EligibilityNode::None => {},
    EligibilityNode::All => push_coalesced(out, s, e),
    EligibilityNode::Leaf(mask) => {
      let mut bits = *mask & bit_mask(s - lo_pos, e - lo_pos);
      while bits != 0 {
        let run_start = usize::try_from(bits.trailing_zeros()).unwrap_or(0);
        let shifted = bits >> run_start;
        let run_len = usize::try_from(shifted.trailing_ones()).unwrap_or(0);
        push_coalesced(out, lo_pos + run_start, lo_pos + run_start + run_len);
        bits &= !bit_mask(run_start, run_start + run_len);
      }
    },
    EligibilityNode::Branch { left, right } => {
      let mid_block = lo_block + ((hi_block - lo_block) >> 1);
      let mid_pos = mid_block << BLOCK_SHIFT;
      if s < mid_pos {
        collect_eligible_pieces(arena, *left, lo_block, mid_block, seq_len, (s, e.min(mid_pos)), out);
      }
      if e > mid_pos {
        collect_eligible_pieces(arena, *right, mid_block, hi_block, seq_len, (s.max(mid_pos), e), out);
      }
    },
  }
}
