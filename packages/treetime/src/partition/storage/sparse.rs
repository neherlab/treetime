use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::MarginalNodeState;
use crate::partition::marginal::sparse::partition::FoldTolerance;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use indexmap::IndexMap;
#[cfg(test)]
use indexmap::map::Entry;
use itertools::{Itertools, izip};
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

  /// Combines two disjoint ranged layouts in O(S_a + S_b) without sorting, optionally merging any profile of `right`
  /// that matches `default` or an existing profile in `left` (or an earlier profile in `right`) and coalescing adjacent
  /// spans. When `matcher` is `None`, keeps all profiles separate while still merging sorted spans in O(S_a + S_b).
  pub(crate) fn merge_disjoint_with(
    left: &Self,
    right: &Self,
    default: &SharedProfiles,
    matcher: Option<ProfileMatch>,
  ) -> Self {
    if right.is_empty() {
      return left.clone();
    }
    let Some(matcher) = matcher else {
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
      return Self::from_sorted_spans(profiles, merged);
    };
    let mut dict = ProfileDict::from_existing(left.profiles.clone(), matcher);
    let mut right_remap: Vec<Option<usize>> = Vec::with_capacity(right.profiles.len());
    let mut any_kept = false;
    for profiles in &right.profiles {
      if matcher.matches(profiles, default) {
        right_remap.push(None);
      } else {
        let (id, _) = dict.find_or_insert(profiles.clone());
        right_remap.push(Some(id));
        any_kept = true;
      }
    }
    if !any_kept {
      return left.clone();
    }
    let profiles = dict.into_profiles();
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
        if let Some(mapped) = right_remap[id] {
          merged.push((start, end, mapped));
        }
        right_idx += 1;
      }
    }
    merged.extend_from_slice(&left_spans[left_idx..]);
    for &(start, end, id) in &right_spans[right_idx..] {
      if let Some(mapped) = right_remap[id] {
        merged.push((start, end, mapped));
      }
    }
    Self::from_sorted_spans(profiles, merged)
  }

  /// Replaces the profile tables while reusing the existing span slice in O(1) when the layout is unchanged.
  pub(crate) fn with_same_spans(&self, profiles: Vec<SharedProfiles>) -> Self {
    debug_assert_eq!(profiles.len(), self.profiles.len());
    Self {
      profiles,
      spans: self.spans.clone(),
    }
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

  #[cfg(test)]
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

/// Comparison rule for deduplicating two complete canonical profile tables.
#[derive(Clone, Copy, Debug)]
pub(crate) enum ProfileMatch {
  /// Every state key and every float bit must match identically.
  ExactBits,
  /// Probability-space fold tolerance (`|a - b| <= tol`, zero matches only zero) across all state rows.
  Tolerance(FoldTolerance),
}

impl ProfileMatch {
  pub(crate) const fn for_probability(fold: FoldTolerance) -> Self {
    if fold.absolute == 0.0 {
      Self::ExactBits
    } else {
      Self::Tolerance(fold)
    }
  }

  #[inline]
  pub(crate) fn matches(self, a: &SharedProfiles, b: &SharedProfiles) -> bool {
    if a.len() != b.len() {
      return false;
    }
    match self {
      Self::ExactBits => izip!(a.iter(), b.iter()).all(|(x, y)| x.state == y.state && same_bits(&x.dis, &y.dis)),
      Self::Tolerance(fold) => {
        izip!(a.iter(), b.iter()).all(|(x, y)| x.state == y.state && fold.is_close(&x.dis, &y.dis))
      },
    }
  }
}

#[inline]
fn same_bits(a: &[f64], b: &[f64]) -> bool {
  a.len() == b.len() && izip!(a, b).all(|(x, y)| x.to_bits() == y.to_bits())
}

#[inline]
fn primary_key(profiles: &SharedProfiles) -> f64 {
  profiles
    .iter()
    .next()
    .and_then(|profile| profile.dis.first().copied())
    .unwrap_or(f64::NAN)
}

#[inline]
fn table_fingerprint(profiles: &SharedProfiles) -> u64 {
  let mut hash = 0xcbf2_9ce4_8422_2325_u64;
  for entry in profiles.iter() {
    hash ^= u64::from(u8::from(entry.state));
    hash = hash.wrapping_mul(0x0100_0000_01b3_u64);
    for &val in &entry.dis {
      hash ^= val.to_bits();
      hash = hash.wrapping_mul(0x0100_0000_01b3_u64);
    }
  }
  hash
}

#[inline]
fn ordered_f64(value: f64) -> u64 {
  let normalized = if value == 0.0 { 0.0 } else { value };
  let bits = normalized.to_bits();
  if bits >> 63 == 0 {
    bits ^ (1_u64 << 63)
  } else {
    !bits
  }
}

const DICT_LINEAR_LIMIT: usize = 16;
const DICT_SCAN_CAP: usize = 32;

enum DictIndex {
  /// Small dictionary (`len <= DICT_LINEAR_LIMIT`): inline `(primary_key, id)` scan, zero extra heap allocation.
  Small(SmallVec<[(f64, usize); DICT_LINEAR_LIMIT]>),
  /// Large exact dictionary: O(1) full-table fingerprint buckets with exact verification (no shifts, no missed dupes).
  ExactHash(IndexMap<u64, SmallVec<[usize; 1]>>),
  /// Large tolerance dictionary: O(1) exact fingerprint map plus O(log R) order-preserving primary-key BTreeMap.
  ToleranceTree {
    exact: IndexMap<u64, SmallVec<[usize; 1]>>,
    ordered: BTreeMap<u64, SmallVec<[usize; 2]>>,
  },
}

/// Bounded-cost dictionary of distinct `SharedProfiles` tables with fixed first-seen representatives.
pub(crate) struct ProfileDict {
  profiles: Vec<SharedProfiles>,
  index: DictIndex,
  matcher: ProfileMatch,
}

impl ProfileDict {
  pub(crate) fn new(matcher: ProfileMatch) -> Self {
    Self {
      profiles: Vec::new(),
      index: DictIndex::Small(SmallVec::new()),
      matcher,
    }
  }

  pub(crate) fn from_existing(profiles: Vec<SharedProfiles>, matcher: ProfileMatch) -> Self {
    let index = if profiles.len() <= DICT_LINEAR_LIMIT {
      DictIndex::Small(
        profiles
          .iter()
          .enumerate()
          .map(|(id, rep)| (primary_key(rep), id))
          .collect(),
      )
    } else {
      Self::build_large_index(&profiles, matcher)
    };
    Self {
      profiles,
      index,
      matcher,
    }
  }

  fn build_large_index(profiles: &[SharedProfiles], matcher: ProfileMatch) -> DictIndex {
    let mut exact: IndexMap<u64, SmallVec<[usize; 1]>> = IndexMap::with_capacity(profiles.len());
    for (id, rep) in profiles.iter().enumerate() {
      exact.entry(table_fingerprint(rep)).or_default().push(id);
    }
    match matcher {
      ProfileMatch::ExactBits => DictIndex::ExactHash(exact),
      ProfileMatch::Tolerance(_) => {
        let mut ordered: BTreeMap<u64, SmallVec<[usize; 2]>> = BTreeMap::new();
        for (id, rep) in profiles.iter().enumerate() {
          let key = primary_key(rep);
          if key.is_finite() {
            ordered.entry(ordered_f64(key)).or_default().push(id);
          }
        }
        DictIndex::ToleranceTree { exact, ordered }
      },
    }
  }

  pub(crate) fn into_profiles(self) -> Vec<SharedProfiles> {
    self.profiles
  }

  /// Returns `(id, matched_existing)`: either an existing representative matching `candidate`, or a newly inserted ID.
  pub(crate) fn find_or_insert(&mut self, candidate: SharedProfiles) -> (usize, bool) {
    let cand_key = primary_key(&candidate);
    if let Some(found) = self.find(&candidate, cand_key) {
      return (found, true);
    }
    let id = self.profiles.len();
    match &mut self.index {
      DictIndex::Small(keys) => {
        self.profiles.push(candidate);
        if self.profiles.len() > DICT_LINEAR_LIMIT {
          self.index = Self::build_large_index(&self.profiles, self.matcher);
        } else {
          keys.push((cand_key, id));
        }
      },
      DictIndex::ExactHash(exact) => {
        let fp = table_fingerprint(&candidate);
        self.profiles.push(candidate);
        exact.entry(fp).or_default().push(id);
      },
      DictIndex::ToleranceTree { exact, ordered } => {
        let fp = table_fingerprint(&candidate);
        self.profiles.push(candidate);
        exact.entry(fp).or_default().push(id);
        if cand_key.is_finite() {
          ordered.entry(ordered_f64(cand_key)).or_default().push(id);
        }
      },
    }
    (id, false)
  }

  fn find(&self, candidate: &SharedProfiles, cand_key: f64) -> Option<usize> {
    match &self.index {
      DictIndex::Small(keys) => {
        let cand_bits = cand_key.to_bits();
        match self.matcher {
          ProfileMatch::ExactBits => {
            for &(rep_key, id) in keys {
              if rep_key.to_bits() == cand_bits && self.matcher.matches(candidate, &self.profiles[id]) {
                return Some(id);
              }
            }
          },
          ProfileMatch::Tolerance(fold) => {
            let tol = fold.absolute;
            for &(rep_key, id) in keys {
              if (rep_key - cand_key).abs() <= tol && self.matcher.matches(candidate, &self.profiles[id]) {
                return Some(id);
              }
            }
          },
        }
        None
      },
      DictIndex::ExactHash(exact) => {
        let fp = table_fingerprint(candidate);
        let bucket = exact.get(&fp)?;
        bucket
          .iter()
          .copied()
          .find(|&id| ProfileMatch::ExactBits.matches(candidate, &self.profiles[id]))
      },
      DictIndex::ToleranceTree { exact, ordered } => {
        let fp = table_fingerprint(candidate);
        if let Some(bucket) = exact.get(&fp)
          && let Some(&id) = bucket
            .iter()
            .find(|&&id| ProfileMatch::ExactBits.matches(candidate, &self.profiles[id]))
        {
          return Some(id);
        }
        let ProfileMatch::Tolerance(fold) = self.matcher else {
          return None;
        };
        if !cand_key.is_finite() {
          return None;
        }
        let lo = ordered_f64(cand_key - fold.absolute);
        let hi = ordered_f64(cand_key + fold.absolute);
        let mut best: Option<usize> = None;
        let mut checked = 0_usize;
        'outer: for (_, bucket) in ordered.range(lo..=hi) {
          for &id in bucket {
            if checked >= DICT_SCAN_CAP {
              break 'outer;
            }
            checked += 1;
            if self.matcher.matches(candidate, &self.profiles[id]) {
              best = Some(best.map_or(id, |prev| prev.min(id)));
            }
          }
        }
        best
      },
    }
  }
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
