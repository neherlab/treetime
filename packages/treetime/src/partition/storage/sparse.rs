use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::MarginalNodeState;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use indexmap::IndexMap;
use indexmap::map::Entry;
use itertools::Itertools;
use ndarray::aview1;
use smallvec::SmallVec;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Index;
use std::sync::Arc;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, AsciiTable, LogLh, Seq, StateSet};
use treetime_utils::interval::range::range_position;
use treetime_utils::interval::range_difference::range_difference;

pub(crate) const INLINE_STATES: usize = 4;

const AMBIGUOUS: u8 = 1;
const UNKNOWN: u8 = 2;
const GAP: u8 = 4;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SparseNodeObs {
  pub(crate) ranges: ObservationRanges,
  pub(crate) composition: Composition,
  pub(crate) fitch: FitchSeqDistribution,
}

impl SparseNodeObs {
  pub(crate) fn empty(alphabet: &Alphabet) -> Self {
    Self {
      ranges: ObservationRanges::default(),
      composition: Composition::new(alphabet),
      fitch: FitchSeqDistribution::default(),
    }
  }

  pub fn new(seq: &Seq, alphabet: &Alphabet) -> Self {
    observe_seq(seq, alphabet)
  }
}

/// What the marginal passes keep at a node: the posterior at the sites where its subtree has data, the ranges where it
/// has none, and the MAP changes of its shared sites.
#[derive(Clone, Debug, Default)]
pub struct SparseNodeState {
  pub(crate) profile: SparseSeqDistribution,
  pub(crate) no_data: Arc<[(usize, usize)]>,
  pub(crate) map_changes: Vec<Sub>,
}

impl SparseNodeState {
  /// The most likely state at a site with a posterior of its own or a MAP change, and the given state elsewhere. Unlike
  /// [`NodePosterior::map_state`] it does not resolve sites where the subtree has no data.
  pub(crate) fn listed_map_state(&self, pos: usize, state: AsciiChar, alphabet: &Alphabet) -> AsciiChar {
    if let Some(change) = self.fixed_change(pos) {
      return change.qry();
    }
    self.profile.variable.get(pos).map_or(state, |posterior| {
      alphabet.char(most_likely_state(&aview1(posterior.dis)).unwrap_or(0))
    })
  }

  pub(crate) fn fixed_change(&self, pos: usize) -> Option<&Sub> {
    Sub::at_position(&self.map_changes, pos)
  }
}

impl MarginalNodeState for SparseNodeState {
  fn log_lh(&self) -> LogLh {
    self.profile.log_lh
  }
}

/// The posterior of a node at every site: the stored profile where its subtree has data, and rows derived from the
/// message of its parent edge where it has none.
///
/// The derived rows are indexed by the reference states of the parent, which can differ from the states of the node
/// where it has a gap or an unknown character. The view keeps these references and resolves them itself, so callers
/// pass the state of the node.
#[derive(Clone, Debug)]
pub(crate) struct NodePosterior<'a> {
  pub(crate) node: &'a SparseNodeState,
  pub(crate) missing: MissingRows,
  /// The reference states of the derived rows, if they differ from the states of the node.
  pub(crate) references: Option<Seq>,
}

impl<'a> NodePosterior<'a> {
  pub(crate) fn posteriors(&'a self, sequence: &'a Seq) -> impl Iterator<Item = (usize, VarPos<'a>)> + 'a {
    let grouped = self
      .missing
      .ranged
      .sorted_ranges()
      .flat_map(move |(start, end, profiles)| {
        (start..end).filter_map(move |pos| {
          let shared = profiles.get(self.reference(pos, sequence[pos]))?;
          Some((
            pos,
            VarPos {
              state: shared.state,
              dis: &shared.dis,
            },
          ))
        })
      });
    let listed = self.node.profile.variable.iter().map(|(&pos, var)| (pos, var));
    let carried = self.missing.variable.iter().map(|(&pos, var)| (pos, var));
    listed
      .merge_by(carried, |a, b| a.0 <= b.0)
      .merge_by(grouped, |a, b| a.0 <= b.0)
  }

  pub(crate) fn own_posterior_at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self
      .node
      .profile
      .variable
      .get(pos)
      .or_else(|| self.missing.at(pos, self.reference(pos, state)))
  }

  fn reference(&self, pos: usize, state: AsciiChar) -> AsciiChar {
    self.references.as_ref().map_or(state, |references| references[pos])
  }

  pub(crate) fn posterior_at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self.own_posterior_at(pos, state).or_else(|| {
      self.node.profile.shared_at(pos, state).map(|shared| VarPos {
        state: shared.state,
        dis: &shared.dis,
      })
    })
  }

  pub(crate) fn map_state(&self, pos: usize, state: AsciiChar, alphabet: &Alphabet) -> AsciiChar {
    if let Some(change) = self.node.fixed_change(pos) {
      return change.qry();
    }
    self.own_posterior_at(pos, state).map_or(state, |posterior| {
      alphabet.char(most_likely_state(&aview1(posterior.dis)).unwrap_or(0))
    })
  }
}

/// The rows of a message on given ranges: explicit sites and ranged tables, without a default table and without counts.
#[derive(Clone, Debug, Default)]
pub struct MissingRows {
  pub(crate) variable: VarPosMap,
  pub(crate) ranged: RangedTables,
}

impl MissingRows {
  /// One row for every reference state on the ranges, including unknown and gap.
  pub(crate) fn uniform(ranges: &[(usize, usize)], dis: &SiteProfile, alphabet: &Alphabet) -> Self {
    if ranges.is_empty() {
      return Self::default();
    }
    let mut profiles = SharedProfiles::default();
    for state in alphabet.canonical().chain([alphabet.unknown(), alphabet.gap()]) {
      profiles.insert(state, dis.clone());
    }
    Self {
      variable: VarPosMap::default(),
      ranged: std::iter::once(SharedTable {
        ranges: ranges.into(),
        profiles,
      })
      .collect(),
    }
  }

  /// The rows of a message on the ranges.
  pub(crate) fn restrict(message: &SparseSeqDistribution, ranges: &[(usize, usize)]) -> Self {
    let mut variable = VarPosMap::default();
    let mut points = Vec::new();
    for &(start, end) in ranges {
      for (pos, profile) in message.variable.profiles_in_range(start, end) {
        points.push((pos, pos + 1));
        variable.insert(pos, profile.state, profile.dis);
      }
    }
    let remaining = range_difference(ranges, &points);
    if remaining.is_empty() {
      return Self {
        variable,
        ranged: RangedTables::default(),
      };
    }
    let src_spans = message.shared.ranged.spans();
    let src_profiles = message.shared.ranged.profiles();
    let mut out_profiles: Vec<SharedProfiles> = Vec::new();
    let mut remap: Vec<Option<usize>> = vec![None; src_profiles.len()];
    let mut default_id: Option<usize> = None;
    let mut out_spans: Vec<(usize, usize, usize)> = Vec::new();

    let mut span_idx = 0;
    for &(mut cur, end) in &remaining {
      while span_idx < src_spans.len() && src_spans[span_idx].1 <= cur {
        span_idx += 1;
      }
      while cur < end {
        while span_idx < src_spans.len() && src_spans[span_idx].1 <= cur {
          span_idx += 1;
        }
        if let Some(&(s_start, s_end, s_id)) = src_spans.get(span_idx)
          && s_start < end
        {
          if cur < s_start {
            let id = *default_id.get_or_insert_with(|| {
              let id = out_profiles.len();
              out_profiles.push(message.shared.default.clone());
              id
            });
            out_spans.push((cur, s_start, id));
            cur = s_start;
          }
          let seg_end = end.min(s_end);
          let id = *remap[s_id].get_or_insert_with(|| {
            let id = out_profiles.len();
            out_profiles.push(src_profiles[s_id].clone());
            id
          });
          out_spans.push((cur, seg_end, id));
          cur = seg_end;
        } else {
          let id = *default_id.get_or_insert_with(|| {
            let id = out_profiles.len();
            out_profiles.push(message.shared.default.clone());
            id
          });
          out_spans.push((cur, end, id));
          cur = end;
        }
      }
    }
    Self {
      variable,
      ranged: RangedTables::from_sorted_spans(out_profiles, out_spans),
    }
  }

  pub(crate) fn map_dis(&self, transform: impl Fn(&[f64]) -> SiteProfile) -> Self {
    let mut variable = VarPosMap::with_capacity(self.variable.len());
    for (&pos, site) in &self.variable {
      variable.insert(pos, site.state, &transform(site.dis));
    }
    Self {
      variable,
      ranged: self.ranged.map_dis(|dis| transform(dis)),
    }
  }

  pub(crate) fn at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self.variable.get(pos).or_else(|| {
      self.ranged.at(pos)?.get(state).map(|shared| VarPos {
        state: shared.state,
        dis: &shared.dis,
      })
    })
  }
}

#[derive(Clone, Default, Debug, PartialEq, Eq)]
#[expect(
  clippy::partial_pub_fields,
  reason = "private fields hold derived state that only the constructor keeps consistent"
)]
pub struct SparseEdgeObs {
  subs_fitch: Vec<Sub>,
  pub indels: Vec<InDel>,
}

impl SparseEdgeObs {
  pub(crate) const fn new(subs_fitch: Vec<Sub>, indels: Vec<InDel>) -> Self {
    Self { subs_fitch, indels }
  }

  pub(crate) fn into_parts(self) -> (Vec<Sub>, Vec<InDel>) {
    (self.subs_fitch, self.indels)
  }

  pub(crate) fn fitch_subs(&self) -> &[Sub] {
    &self.subs_fitch
  }

  pub(crate) fn set_fitch_subs(&mut self, subs: Vec<Sub>) {
    self.subs_fitch = subs;
  }

  pub(crate) fn extend_fitch_subs(&mut self, subs: impl IntoIterator<Item = Sub>) {
    self.subs_fitch.extend(subs);
  }

  pub(crate) fn invert_fitch_subs(&mut self) {
    for sub in &mut self.subs_fitch {
      sub.invert();
    }
  }
}

#[derive(Clone, Default, Debug)]
pub struct SparseEdgeBackward {
  pub(crate) msg_to_parent: SparseSeqDistribution,
  /// The same allocation as `no_data` of the child.
  pub(crate) child_no_data: Arc<[(usize, usize)]>,
}

#[derive(Clone, Default, Debug)]
pub struct SparseEdgeForward {
  pub(crate) resolved_indels: Option<Box<[InDel]>>,
  pub(crate) msg_to_child: SparseSeqDistribution,

  pub(crate) branch_length: f64,
  pub(crate) endpoints: Option<(GraphNodeKey, GraphNodeKey)>,
  pub(crate) insertion_changes: Option<Box<[(usize, AsciiChar, AsciiChar)]>>,
}

#[derive(Clone, Debug, Default)]
pub struct SparseSeqDistribution {
  pub(crate) variable: VarPosMap,

  pub(crate) shared: SharedTables,

  pub(crate) log_lh: LogLh,
}

impl SparseSeqDistribution {
  pub(crate) fn shared_at(&self, pos: usize, state: AsciiChar) -> Option<&SharedProfile> {
    self.shared.at(pos).get(state)
  }

  #[cfg(test)]
  pub(crate) fn profile_at(&self, pos: usize, state: AsciiChar) -> Option<&[f64]> {
    self
      .variable
      .get(pos)
      .map(|site| site.dis)
      .or_else(|| self.shared_at(pos, state).map(|shared| shared.dis.as_slice()))
  }
}

/// Profiles of the sites that have no profile of their own, by the reference state of the site: one table per group of
/// ranges, and a default table for all other sites.
#[derive(Clone, Debug, Default)]
pub struct SharedTables {
  pub(crate) default: SharedProfiles,
  pub(crate) ranged: RangedTables,
}

impl SharedTables {
  pub(crate) fn new(default: SharedProfiles, ranged: impl IntoIterator<Item = SharedTable>) -> Self {
    Self {
      default,
      ranged: ranged.into_iter().collect(),
    }
  }

  pub(crate) const fn with_ranged(default: SharedProfiles, ranged: RangedTables) -> Self {
    Self { default, ranged }
  }

  /// All tables, the default first.
  pub(crate) fn tables(&self) -> impl Iterator<Item = &SharedProfiles> {
    std::iter::once(&self.default).chain(self.ranged.profiles().iter())
  }

  /// The table that covers a site.
  pub(crate) fn at(&self, pos: usize) -> &SharedProfiles {
    self.ranged.at(pos).unwrap_or(&self.default)
  }

  pub(crate) fn map_dis(&self, transform: impl Fn(&SiteProfile) -> SiteProfile) -> Self {
    Self {
      default: self.default.map_dis(&transform),
      ranged: self.ranged.map_dis(&transform),
    }
  }
}

/// Shared tables that each cover their own ranges of sites, without a table for the sites outside these ranges.
///
/// `profiles` holds the dictionary of distinct profile tables, and `spans` holds sorted, disjoint, coalesced half-open
/// intervals `(start, end, profile_id)`.
#[derive(Clone, Debug, Default)]
pub struct RangedTables {
  profiles: Vec<SharedProfiles>,
  spans: Option<RangeIndex>,
}

impl RangedTables {
  pub(crate) const fn is_empty(&self) -> bool {
    self.profiles.is_empty()
  }

  pub(crate) const fn len(&self) -> usize {
    self.profiles.len()
  }

  pub(crate) fn profiles(&self) -> &[SharedProfiles] {
    &self.profiles
  }

  pub(crate) fn profile(&self, index: usize) -> &SharedProfiles {
    &self.profiles[index]
  }

  pub(crate) fn spans(&self) -> &[(usize, usize, usize)] {
    self.spans.as_deref().unwrap_or_default()
  }

  #[cfg(test)]
  pub(crate) fn ranges_of(&self, index: usize) -> Vec<(usize, usize)> {
    self
      .spans()
      .iter()
      .filter(|&&(_, _, id)| id == index)
      .map(|&(start, end, _)| (start, end))
      .collect()
  }

  /// Intersects sorted disjoint `domain` intervals with `self.spans()`, returning uncovered portions (default) and
  /// per-profile covered ranges.
  pub(crate) fn partition_domain(&self, domain: &[(usize, usize)]) -> (Vec<(usize, usize)>, BTreeMap<usize, Vec<(usize, usize)>>) {
    let spans = self.spans();
    let mut default_ranges: Vec<(usize, usize)> = Vec::new();
    let mut table_ranges: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    let mut span_idx = 0;
    for &(mut cur, end) in domain {
      while cur < end {
        while span_idx < spans.len() && spans[span_idx].1 <= cur {
          span_idx += 1;
        }
        if let Some(&(s_start, s_end, id)) = spans.get(span_idx)
          && s_start < end
        {
          if cur < s_start {
            default_ranges.push((cur, s_start));
            cur = s_start;
          }
          let seg_end = end.min(s_end);
          table_ranges.entry(id).or_default().push((cur, seg_end));
          cur = seg_end;
        } else {
          default_ranges.push((cur, end));
          cur = end;
        }
      }
    }
    (default_ranges, table_ranges)
  }

  pub(crate) fn from_sorted_spans(profiles: Vec<SharedProfiles>, spans: Vec<(usize, usize, usize)>) -> Self {
    let mut coalesced: Vec<(usize, usize, usize)> = Vec::with_capacity(spans.len());
    for (start, end, id) in spans {
      if start >= end {
        continue;
      }
      debug_assert!(id < profiles.len());
      match coalesced.last_mut() {
        Some(last) if last.1 == start && last.2 == id => last.1 = end,
        _ => {
          debug_assert!(coalesced.last().is_none_or(|last| last.1 <= start));
          coalesced.push((start, end, id));
        },
      }
    }
    Self {
      profiles,
      spans: (!coalesced.is_empty()).then(|| coalesced.into()),
    }
  }

  pub(crate) fn from_unsorted_spans(profiles: Vec<SharedProfiles>, mut spans: Vec<(usize, usize, usize)>) -> Self {
    spans.sort_unstable();
    Self::from_sorted_spans(profiles, spans)
  }

  /// Combines two disjoint ranged layouts in O(S_a + S_b) without sorting.
  pub(crate) fn merge_disjoint(left: &Self, right: &Self) -> Self {
    if right.is_empty() {
      return left.clone();
    }
    if left.is_empty() {
      return right.clone();
    }
    let offset = left.profiles.len();
    let mut profiles = Vec::with_capacity(left.profiles.len() + right.profiles.len());
    profiles.extend(left.profiles.iter().cloned());
    profiles.extend(right.profiles.iter().cloned());
    let left_spans = left.spans();
    let right_spans = right.spans();
    let mut merged = Vec::with_capacity(left_spans.len() + right_spans.len());
    let (mut left_idx, mut right_idx) = (0, 0);
    while left_idx < left_spans.len() && right_idx < right_spans.len() {
      if left_spans[left_idx].0 < right_spans[right_idx].0 {
        merged.push(left_spans[left_idx]);
        left_idx += 1;
      } else {
        let (start, end, id) = right_spans[right_idx];
        merged.push((start, end, id + offset));
        right_idx += 1;
      }
    }
    merged.extend_from_slice(&left_spans[left_idx..]);
    merged.extend(
      right_spans[right_idx..]
        .iter()
        .map(|&(start, end, id)| (start, end, id + offset)),
    );
    Self::from_sorted_spans(profiles, merged)
  }

  pub(crate) fn index_at(&self, pos: usize) -> Option<usize> {
    let spans = self.spans.as_deref()?;
    range_position(spans, pos, |&(start, end, _)| (start, end)).map(|i| spans[i].2)
  }

  pub(crate) fn at(&self, pos: usize) -> Option<&SharedProfiles> {
    self.index_at(pos).map(|table| &self.profiles[table])
  }

  pub(crate) fn sorted_ranges(&self) -> impl Iterator<Item = (usize, usize, &SharedProfiles)> {
    self
      .spans()
      .iter()
      .map(|&(start, end, table)| (start, end, &self.profiles[table]))
  }

  pub(crate) fn retained(self, mut keep: impl FnMut(&SharedProfiles) -> bool) -> Self {
    let mut remap: Vec<Option<usize>> = Vec::with_capacity(self.profiles.len());
    let mut new_profiles = Vec::with_capacity(self.profiles.len());
    for profiles in self.profiles {
      if keep(&profiles) {
        remap.push(Some(new_profiles.len()));
        new_profiles.push(profiles);
      } else {
        remap.push(None);
      }
    }
    if new_profiles.len() == remap.len() {
      return Self {
        profiles: new_profiles,
        spans: self.spans,
      };
    }
    let spans = self
      .spans
      .as_deref()
      .unwrap_or_default()
      .iter()
      .filter_map(|&(start, end, id)| remap[id].map(|new_id| (start, end, new_id)))
      .collect();
    Self::from_sorted_spans(new_profiles, spans)
  }

  pub(crate) fn interned(self) -> Self {
    let mut merged: IndexMap<Vec<(AsciiChar, Vec<u64>)>, usize> = IndexMap::new();
    let mut new_profiles: Vec<SharedProfiles> = Vec::with_capacity(self.profiles.len());
    let mut remap: Vec<usize> = Vec::with_capacity(self.profiles.len());
    for profiles in &self.profiles {
      let key = profiles
        .iter()
        .map(|profile| (profile.state, profile.dis.iter().map(|v| v.to_bits()).collect()))
        .collect_vec();
      match merged.entry(key) {
        Entry::Occupied(entry) => {
          remap.push(*entry.get());
        },
        Entry::Vacant(entry) => {
          let dst = new_profiles.len();
          entry.insert(dst);
          new_profiles.push(profiles.clone());
          remap.push(dst);
        },
      }
    }
    if new_profiles.len() == self.profiles.len() {
      return self;
    }
    let spans = self
      .spans
      .as_deref()
      .unwrap_or_default()
      .iter()
      .map(|&(start, end, id)| (start, end, remap[id]))
      .collect();
    Self::from_sorted_spans(new_profiles, spans)
  }

  pub(crate) fn map_dis(&self, transform: impl Fn(&SiteProfile) -> SiteProfile) -> Self {
    Self {
      profiles: self.profiles.iter().map(|p| p.map_dis(&transform)).collect(),
      spans: self.spans.clone(),
    }
  }

  #[cfg(test)]
  pub(crate) fn spans_arc(&self) -> Option<&RangeIndex> {
    self.spans.as_ref()
  }
}

impl FromIterator<SharedTable> for RangedTables {
  fn from_iter<I: IntoIterator<Item = SharedTable>>(tables: I) -> Self {
    let mut profiles = Vec::new();
    let mut spans = Vec::new();
    for table in tables {
      let id = profiles.len();
      for &(a, b) in table.ranges.iter() {
        if a < b {
          spans.push((a, b, id));
        }
      }
      profiles.push(table.profiles);
    }
    Self::from_unsorted_spans(profiles, spans)
  }
}

#[derive(Clone, Debug, Default)]
pub struct SharedTable {
  pub(crate) ranges: Arc<[(usize, usize)]>,
  pub(crate) profiles: SharedProfiles,
}

type RangeIndex = Arc<[(usize, usize, usize)]>;

#[derive(Clone, Debug, Default)]
pub struct SharedProfiles {
  entries: SmallVec<[SharedProfile; INLINE_STATES]>,
}

impl SharedProfiles {
  pub(crate) fn get(&self, state: AsciiChar) -> Option<&SharedProfile> {
    let index = self.entries.partition_point(|entry| entry.state < state);
    self.entries.get(index).filter(|entry| entry.state == state)
  }

  pub(crate) fn insert(&mut self, state: AsciiChar, dis: SiteProfile) {
    let entry = SharedProfile { state, dis };
    if self.entries.last().is_none_or(|last| last.state < state) {
      self.entries.push(entry);
      return;
    }
    match self.entries.binary_search_by_key(&state, |entry| entry.state) {
      Ok(index) => self.entries[index] = entry,
      Err(index) => self.entries.insert(index, entry),
    }
  }

  pub(crate) fn iter(&self) -> impl Iterator<Item = &SharedProfile> {
    self.entries.iter()
  }

  pub(crate) fn len(&self) -> usize {
    self.entries.len()
  }

  pub(crate) fn map_dis(&self, transform: impl Fn(&SiteProfile) -> SiteProfile) -> Self {
    Self {
      entries: self
        .entries
        .iter()
        .map(|entry| SharedProfile {
          state: entry.state,
          dis: transform(&entry.dis),
        })
        .collect(),
    }
  }
}

impl Index<AsciiChar> for SharedProfiles {
  type Output = SharedProfile;

  #[expect(
    clippy::expect_used,
    reason = "a state without a shared profile is a programming error, as an absent key is for a map index"
  )]
  fn index(&self, state: AsciiChar) -> &SharedProfile {
    self.get(state).expect("state has no shared profile")
  }
}

#[derive(Clone, Debug)]
pub struct SharedProfile {
  pub(crate) state: AsciiChar,
  pub(crate) dis: SiteProfile,
}

impl SharedProfile {
  pub(crate) fn mode(&self, alphabet: &Alphabet) -> AsciiChar {
    most_likely_state(&aview1(&self.dis)).map_or(self.state, |index| alphabet.char(index))
  }
}

pub(crate) type SiteProfile = SmallVec<[f64; INLINE_STATES]>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FitchNodeData {
  pub(crate) seq: FitchSeqInfo,
}

impl FitchNodeData {
  pub fn new(seq: Seq, alphabet: &Alphabet) -> Self {
    Self {
      seq: FitchSeqInfo {
        obs: SparseNodeObs::new(&seq, alphabet),
        sequence: seq,
        variable_indel: BTreeSet::new(),
      },
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FitchSeqInfo {
  pub(crate) obs: SparseNodeObs,
  pub(crate) sequence: Seq,
  pub(crate) variable_indel: BTreeSet<(usize, usize)>,
}

#[derive(Clone, Copy, Debug)]
pub struct VarPos<'a> {
  pub(crate) dis: &'a [f64],
  pub(crate) state: AsciiChar,
}

fn observe_seq(seq: &Seq, alphabet: &Alphabet) -> SparseNodeObs {
  let flags = char_flags(alphabet);
  let mut variable = Vec::new();
  let mut unknown = RangeRuns::default();
  let mut gaps = RangeRuns::default();
  let mut previous = 0_u8;
  for (pos, &c) in seq.iter().enumerate() {
    let current = flags[c];
    if current & AMBIGUOUS != 0 {
      variable.push((pos, alphabet.char_to_set(c)));
    }
    if current != previous {
      unknown.step(pos, current & UNKNOWN != 0);
      gaps.step(pos, current & GAP != 0);
      previous = current;
    }
  }
  let unknown = unknown.finish(seq.len());
  let gaps = gaps.finish(seq.len());
  SparseNodeObs {
    ranges: ObservationRanges::new(unknown, gaps),
    composition: Composition::with_seq(seq, alphabet),
    fitch: FitchSeqDistribution {
      variable: variable.into_iter().collect(),
      ..Default::default()
    },
  }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FitchSeqDistribution {
  pub(crate) variable: BTreeMap<usize, StateSet>,

  pub(crate) chosen_state: BTreeMap<usize, AsciiChar>,
}

impl FitchSeqDistribution {
  pub(crate) fn ambiguous_calls<'a>(&'a self, alphabet: &'a Alphabet) -> impl Iterator<Item = (usize, AsciiChar)> + 'a {
    self
      .variable
      .iter()
      .map(|(&pos, &set)| (pos, alphabet.set_to_char(set)))
  }

  pub(crate) fn restore_observations(&self, sequence: &mut Seq, unknown: &[(usize, usize)], alphabet: &Alphabet) {
    for &(start, end) in unknown {
      sequence[start..end].fill(alphabet.unknown());
    }
    for (pos, symbol) in self.ambiguous_calls(alphabet) {
      sequence[pos] = symbol;
    }
  }
}

fn char_flags(alphabet: &Alphabet) -> AsciiTable<u8> {
  AsciiTable::from_fn(|c| {
    let mut flags = 0;
    if alphabet.is_ambiguous(c) {
      flags |= AMBIGUOUS;
    }
    if c == alphabet.unknown() {
      flags |= UNKNOWN;
    }
    if c == alphabet.gap() {
      flags |= GAP;
    }
    flags
  })
}

#[derive(Debug, Default)]
struct RangeRuns {
  ranges: Vec<(usize, usize)>,
  start: Option<usize>,
}

impl RangeRuns {
  fn step(&mut self, pos: usize, inside: bool) {
    match (inside, self.start) {
      (true, None) => self.start = Some(pos),
      (false, Some(start)) => {
        self.ranges.push((start, pos));
        self.start = None;
      },
      _ => {},
    }
  }

  fn finish(mut self, length: usize) -> Vec<(usize, usize)> {
    if let Some(start) = self.start {
      self.ranges.push((start, length));
    }
    self.ranges
  }
}
