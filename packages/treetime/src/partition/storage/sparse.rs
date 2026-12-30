use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::MarginalNodeState;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use indexmap::IndexMap;
use indexmap::map::Entry;
use itertools::Itertools;
use ndarray::aview1;
use smallvec::SmallVec;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Index;
use std::sync::Arc;
use treetime_primitives::{AsciiChar, AsciiTable, LogLh, Seq, StateSet};
use treetime_utils::interval::range::{range_contains, range_position};
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::make_internal_error;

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
      .flat_map(move |(start, end, table)| {
        (start..end).filter_map(move |pos| {
          let shared = table.profiles.get(self.reference(pos, sequence[pos]))?;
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
  /// One row for every reference state on the ranges, including unknown and gap, with no counts.
  pub(crate) fn uniform(ranges: &[(usize, usize)], dis: &SiteProfile, alphabet: &Alphabet) -> Self {
    if ranges.is_empty() {
      return Self::default();
    }
    let mut profiles = SharedProfiles::default();
    for state in alphabet.canonical().chain([alphabet.unknown(), alphabet.gap()]) {
      profiles.insert(state, 0, dis.clone());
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

  /// The rows of a message on the ranges. The counts of shared rows are set to zero, because the restricted ranges
  /// hold a different number of positions; callers that need multiplicities count them on the ranges.
  pub(crate) fn restrict(message: &SparseSeqDistribution, ranges: &[(usize, usize)]) -> Self {
    let mut variable = VarPosMap::default();
    let mut points = Vec::new();
    for &(start, end) in ranges {
      for (pos, profile) in message.variable.profiles_in_range(start, end) {
        points.push((pos, pos + 1));
        variable.insert(pos, profile.state, profile.dis);
      }
    }
    let mut remaining = range_difference(ranges, &points);
    let mut tables = Vec::new();
    for table in message.shared.ranged.tables() {
      if remaining.is_empty() {
        break;
      }
      let held = range_intersection(&[remaining.clone(), table.ranges.to_vec()]);
      if !held.is_empty() {
        remaining = range_difference(&remaining, &held);
        tables.push(SharedTable {
          ranges: held.into(),
          profiles: table.profiles.uncounted(),
        });
      }
    }
    if !remaining.is_empty() {
      tables.push(SharedTable {
        ranges: remaining.into(),
        profiles: message.shared.default.uncounted(),
      });
    }
    Self {
      variable,
      ranged: tables.into_iter().collect(),
    }
  }

  /// The rows of a message on the ranges, with their counts. Every table of the message must lie within the ranges or
  /// outside them, and no site of the ranges may fall to the default table.
  pub(crate) fn within(message: &SparseSeqDistribution, ranges: &[(usize, usize)]) -> Result<Self, Report> {
    let mut variable = VarPosMap::default();
    for &(start, end) in ranges {
      for (pos, profile) in message.variable.profiles_in_range(start, end) {
        variable.insert(pos, profile.state, profile.dis);
      }
    }
    // Explicit sites inside a table are covered by its ranges.
    let mut covered = variable
      .keys()
      .filter(|&&pos| message.shared.ranged.index_at(pos).is_none())
      .count();
    let mut tables = Vec::new();
    for table in message.shared.ranged.tables() {
      let Some(&(start, _)) = table.ranges.first() else {
        continue;
      };
      if range_contains(ranges, start) {
        if !range_difference(&table.ranges, ranges).is_empty() {
          return make_internal_error!("A table from position {start} crosses the boundary of the restricted ranges");
        }
        covered += table.ranges.iter().map(|(start, end)| end - start).sum::<usize>();
        tables.push(table.clone());
      }
    }
    let total: usize = ranges.iter().map(|(start, end)| end - start).sum();
    if covered != total {
      return make_internal_error!(
        "The restricted ranges hold {total} sites, but its tables and sites cover {covered}"
      );
    }
    Ok(Self {
      variable,
      ranged: tables.into_iter().collect(),
    })
  }

  /// Sets the count of every shared row by its state.
  pub(crate) fn map_counts(mut self, count: impl Fn(AsciiChar) -> usize) -> Self {
    for table in &mut self.ranged.tables {
      for entry in &mut table.profiles.entries {
        entry.count = count(entry.state);
      }
    }
    self
  }

  /// Transforms every row together with the number of sites it stands for: one for an explicit site.
  pub(crate) fn map_rows(&self, mut transform: impl FnMut(&[f64], usize) -> SiteProfile) -> Self {
    let mut variable = VarPosMap::with_capacity(self.variable.len());
    for (&pos, site) in &self.variable {
      variable.insert(pos, site.state, &transform(site.dis, 1));
    }
    let mut ranged = self.ranged.clone();
    for table in &mut ranged.tables {
      for entry in &mut table.profiles.entries {
        entry.dis = transform(&entry.dis, entry.count);
      }
    }
    Self { variable, ranged }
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

  /// All tables, the default first.
  pub(crate) fn tables(&self) -> impl Iterator<Item = &SharedProfiles> {
    std::iter::once(&self.default).chain(self.ranged.tables().iter().map(|table| &table.profiles))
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
#[derive(Clone, Debug, Default)]
pub struct RangedTables {
  tables: Vec<SharedTable>,
  index: Option<RangeIndex>,
}

impl RangedTables {
  pub(crate) fn tables(&self) -> &[SharedTable] {
    &self.tables
  }

  pub(crate) fn index_at(&self, pos: usize) -> Option<usize> {
    let index = self.index.as_deref()?;
    range_position(index, pos, |&(start, end, _)| (start, end)).map(|i| index[i].2)
  }

  pub(crate) fn at(&self, pos: usize) -> Option<&SharedProfiles> {
    self.index_at(pos).map(|table| &self.tables[table].profiles)
  }

  pub(crate) fn sorted_ranges(&self) -> impl Iterator<Item = (usize, usize, &SharedTable)> {
    self
      .index
      .as_deref()
      .unwrap_or_default()
      .iter()
      .map(|&(start, end, table)| (start, end, &self.tables[table]))
  }

  pub(crate) fn profiles_mut(&mut self, table: usize) -> &mut SharedProfiles {
    &mut self.tables[table].profiles
  }

  pub(crate) fn profile_mut(&mut self, table: usize, state: AsciiChar) -> Option<&mut SharedProfile> {
    self.tables[table]
      .profiles
      .entries
      .iter_mut()
      .find(|profile| profile.state == state)
  }

  pub(crate) fn retained(self, mut keep: impl FnMut(&SharedTable) -> bool) -> Self {
    let before = self.tables.len();
    let tables = self.tables.iter().filter(|table| keep(table)).cloned().collect_vec();
    if tables.len() == before {
      return self;
    }
    tables.into_iter().collect()
  }

  pub(crate) fn interned(self) -> Self {
    let mut merged: IndexMap<Vec<(AsciiChar, Vec<u64>)>, (Vec<(usize, usize)>, SharedProfiles)> = IndexMap::new();
    for table in &self.tables {
      let key = table
        .profiles
        .iter()
        .map(|profile| (profile.state, profile.dis.iter().map(|v| v.to_bits()).collect()))
        .collect_vec();
      match merged.entry(key) {
        Entry::Occupied(mut entry) => {
          let (ranges, profiles) = entry.get_mut();
          ranges.extend(table.ranges.iter().copied());
          for (into, from) in profiles.entries.iter_mut().zip(table.profiles.iter()) {
            into.count += from.count;
          }
        },
        Entry::Vacant(entry) => {
          entry.insert((table.ranges.to_vec(), table.profiles.clone()));
        },
      }
    }
    if merged.len() == self.tables.len() {
      return self;
    }
    merged
      .into_values()
      .map(|(mut ranges, profiles)| {
        ranges.sort_unstable();
        let mut coalesced: Vec<(usize, usize)> = Vec::with_capacity(ranges.len());
        for (start, end) in ranges {
          match coalesced.last_mut() {
            Some(last) if last.1 == start => last.1 = end,
            _ => coalesced.push((start, end)),
          }
        }
        SharedTable {
          ranges: coalesced.into(),
          profiles,
        }
      })
      .collect()
  }

  pub(crate) fn map_dis(&self, transform: impl Fn(&SiteProfile) -> SiteProfile) -> Self {
    Self {
      tables: self
        .tables
        .iter()
        .map(|table| SharedTable {
          ranges: Arc::clone(&table.ranges),
          profiles: table.profiles.map_dis(&transform),
        })
        .collect(),
      index: self.index.clone(),
    }
  }
}

impl FromIterator<SharedTable> for RangedTables {
  fn from_iter<I: IntoIterator<Item = SharedTable>>(tables: I) -> Self {
    let tables = tables.into_iter().collect_vec();
    let mut index = tables
      .iter()
      .enumerate()
      .flat_map(|(i, table)| table.ranges.iter().map(move |&(a, b)| (a, b, i)))
      .collect_vec();
    index.sort_unstable();
    debug_assert!(index.is_sorted_by(|a, b| a.1 <= b.0));
    Self {
      tables,
      index: (!index.is_empty()).then(|| index.into()),
    }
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

  pub(crate) fn insert(&mut self, state: AsciiChar, count: usize, dis: SiteProfile) {
    let entry = SharedProfile { state, count, dis };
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

  /// Takes one site of a state out of the row: the row of the site, if the row stands for a site.
  pub(crate) fn take_one(&mut self, state: AsciiChar) -> Option<SiteProfile> {
    let index = self.entries.partition_point(|entry| entry.state < state);
    let entry = self.entries.get_mut(index).filter(|entry| entry.state == state)?;
    entry.count = entry.count.checked_sub(1)?;
    Some(entry.dis.clone())
  }

  pub(crate) fn len(&self) -> usize {
    self.entries.len()
  }

  pub(crate) fn uncounted(&self) -> Self {
    Self {
      entries: self
        .entries
        .iter()
        .map(|entry| SharedProfile {
          count: 0,
          ..entry.clone()
        })
        .collect(),
    }
  }

  pub(crate) fn map_dis(&self, transform: impl Fn(&SiteProfile) -> SiteProfile) -> Self {
    Self {
      entries: self
        .entries
        .iter()
        .map(|entry| SharedProfile {
          state: entry.state,
          count: entry.count,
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
  pub(crate) count: usize,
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
