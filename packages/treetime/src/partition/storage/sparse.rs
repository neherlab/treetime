use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::MarginalNodeState;
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use crate::seq::indel::InDel;
use crate::seq::mutation::{Sub, compose_substitutions};
use eyre::Report;
use itertools::Itertools;
use maplit::btreemap;
use ndarray::{Array1, aview1};
use smallvec::SmallVec;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Deref, Index};
use std::sync::Arc;
use treetime_primitives::{AsciiChar, AsciiTable, LogLh, Seq, StateSet};
use treetime_utils::interval::range::range_position;
use treetime_utils::interval::range_union::range_union;

pub(crate) const INLINE_STATES: usize = 4;

const AMBIGUOUS: u8 = 1;
const UNKNOWN: u8 = 2;
const GAP: u8 = 4;

#[derive(Clone, Debug)]
pub struct SparseNodeObs {
  pub(crate) unknown: Vec<(usize, usize)>,
  pub(crate) gaps: Vec<(usize, usize)>,
  pub(crate) non_char: Vec<(usize, usize)>,
  pub(crate) composition: Composition,
  pub(crate) fitch: FitchSeqDistribution,
}

impl SparseNodeObs {
  pub(crate) fn empty(alphabet: &Alphabet) -> Self {
    Self {
      unknown: vec![],
      gaps: vec![],
      non_char: vec![],
      composition: Composition::new(alphabet),
      fitch: FitchSeqDistribution {
        variable: btreemap! {},
        variable_indel: BTreeSet::new(),
        chosen_state: btreemap! {},
      },
    }
  }

  pub fn new(seq: &Seq, alphabet: &Alphabet) -> Self {
    let SeqObservation {
      unknown,
      gaps,
      non_char,
      composition,
      fitch,
    } = observe_seq(seq, alphabet);
    Self {
      unknown,
      gaps,
      non_char,
      composition,
      fitch,
    }
  }
}

#[derive(Clone, Debug, Default)]
pub struct SparseNodeState {
  pub(crate) profile: SparseSeqDistribution,
  pub(crate) outside: Outside,
  // Fixed sites whose posterior mode differs from their parsimony label.
  pub(crate) map_changes: Vec<Sub>,
}

impl SparseNodeState {
  pub(crate) fn posteriors<'a>(&'a self, sequence: &'a Seq) -> impl Iterator<Item = (usize, VarPos<'a>)> + 'a {
    let grouped = self
      .outside
      .groups
      .sorted_ranges()
      .flat_map(move |(start, end, group)| {
        (start..end).filter_map(move |pos| {
          let fixed = group.fixed.get(sequence[pos])?;
          Some((
            pos,
            VarPos {
              state: fixed.state,
              dis: &fixed.dis,
            },
          ))
        })
      });
    let listed = self.profile.variable.iter().map(|(&pos, var)| (pos, var));
    let carried = self.outside.variable.iter().map(|(&pos, var)| (pos, var));
    listed
      .merge_by(carried, |a, b| a.0 <= b.0)
      .merge_by(grouped, |a, b| a.0 <= b.0)
  }

  pub(crate) fn own_posterior_at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self.profile.variable.get(pos).or_else(|| self.outside.at(pos, state))
  }

  pub(crate) fn posterior_at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self.own_posterior_at(pos, state).or_else(|| {
      self.profile.fixed_at(pos, state).map(|fixed| VarPos {
        state: fixed.state,
        dis: &fixed.dis,
      })
    })
  }

  pub(crate) fn fixed_change(&self, pos: usize) -> Option<&Sub> {
    self
      .map_changes
      .binary_search_by_key(&pos, Sub::pos)
      .ok()
      .map(|index| &self.map_changes[index])
  }

  pub(crate) fn map_state(&self, pos: usize, state: AsciiChar, alphabet: &Alphabet) -> AsciiChar {
    if let Some(change) = self.fixed_change(pos) {
      return change.qry();
    }
    self.own_posterior_at(pos, state).map_or(state, |posterior| {
      alphabet.char(most_likely_state(&aview1(posterior.dis)).unwrap_or(0))
    })
  }
}

impl MarginalNodeState for SparseNodeState {
  fn log_lh(&self) -> LogLh {
    self.profile.log_lh
  }
}

#[derive(Clone, Debug, Default)]
pub struct Outside {
  pub(crate) variable: VarPosMap,
  pub(crate) groups: PartialGroups,
}

impl Outside {
  pub(crate) fn equilibrium(ranges: Vec<(usize, usize)>, pi: &Array1<f64>, alphabet: &Alphabet) -> Self {
    if ranges.is_empty() {
      return Self::default();
    }
    let dis: SiteProfile = pi.iter().copied().collect();
    let mut fixed = FixedProfiles::default();
    for state in alphabet.canonical().chain([alphabet.unknown(), alphabet.gap()]) {
      fixed.insert(state, 0, dis.clone());
    }
    Self {
      variable: VarPosMap::default(),
      groups: std::iter::once(PartialGroup {
        ranges: ranges.into(),
        fixed,
      })
      .collect(),
    }
  }

  pub(crate) fn at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self.variable.get(pos).or_else(|| {
      let group = self.groups.group_at(pos)?;
      self.groups[group].fixed.get(state).map(|fixed| VarPos {
        state: fixed.state,
        dis: &fixed.dis,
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

  pub(crate) fn chain_fitch_subs(&self, suffix: &[Sub]) -> Result<Vec<Sub>, Report> {
    compose_substitutions(&self.subs_fitch, suffix)
  }
}

#[derive(Clone, Default, Debug)]
pub struct SparseEdgeBackward {
  pub(crate) msg_to_parent: SparseSeqDistribution,
  pub(crate) msg_from_child: SparseSeqDistribution,
  // Coverage of the child subtree in the current partition. Internal Fitch gaps
  // can have observed descendants, so only tips can use non_char directly.
  pub(crate) child_no_data: Vec<(usize, usize)>,
}

#[derive(Clone, Default, Debug)]
pub struct SparseEdgeForward {
  // Only present if an inferred letter differs from an indel's Fitch payload.
  pub(crate) resolved_indels: Option<Box<[InDel]>>,
  pub(crate) msg_to_child: SparseSeqDistribution,

  // Recreate the transition matrix only if a tip posterior is requested.
  pub(crate) branch_length: f64,
}

#[derive(Clone, Debug, Default)]
pub struct SparseSeqDistribution {
  pub(crate) variable: VarPosMap,

  pub(crate) fixed: FixedProfiles,

  pub(crate) log_lh: LogLh,

  pub(crate) partial: PartialGroups,
}

impl SparseSeqDistribution {
  pub(crate) fn group_at(&self, pos: usize) -> Option<usize> {
    self.partial.group_at(pos)
  }

  pub(crate) fn fixed_profiles_at(&self, pos: usize) -> &FixedProfiles {
    self
      .group_at(pos)
      .map_or(&self.fixed, |index| &self.partial[index].fixed)
  }

  pub(crate) fn fixed_at(&self, pos: usize, state: AsciiChar) -> Option<&FixedProfile> {
    self.fixed_profiles_at(pos).get(state)
  }

  pub(crate) fn profile_at(&self, pos: usize, state: AsciiChar) -> Option<&[f64]> {
    self
      .variable
      .get(pos)
      .map(|site| site.dis)
      .or_else(|| self.fixed_at(pos, state).map(|fixed| fixed.dis.as_slice()))
  }
}

#[derive(Clone, Debug, Default)]
pub struct PartialGroup {
  pub(crate) ranges: Arc<[(usize, usize)]>,
  pub(crate) fixed: FixedProfiles,
}

// Sorted (start, end, group) entries shared across propagation.
type GroupIndex = Arc<[(usize, usize, usize)]>;

#[derive(Clone, Debug, Default)]
pub struct PartialGroups {
  groups: Vec<PartialGroup>,
  index: Option<GroupIndex>,
}

impl PartialGroups {
  /// Propagation changes the distributions but preserves range membership and order.
  pub(crate) fn map_dis(&self, transform: impl Fn(&SiteProfile) -> SiteProfile) -> Self {
    Self {
      groups: self
        .iter()
        .map(|group| PartialGroup {
          ranges: Arc::clone(&group.ranges),
          fixed: group.fixed.map_dis(&transform),
        })
        .collect(),
      index: self.index.clone(),
    }
  }

  pub(crate) fn fixed_mut(&mut self, group: usize, state: AsciiChar) -> Option<&mut FixedProfile> {
    self.groups[group]
      .fixed
      .entries
      .iter_mut()
      .find(|profile| profile.state == state)
  }

  pub(crate) fn sorted_ranges(&self) -> impl Iterator<Item = (usize, usize, &PartialGroup)> {
    self
      .index
      .as_deref()
      .unwrap_or_default()
      .iter()
      .map(|&(start, end, group)| (start, end, &self.groups[group]))
  }

  pub(crate) fn group_at(&self, pos: usize) -> Option<usize> {
    let index = self.index.as_deref()?;
    range_position(index, pos, |&(start, end, _)| (start, end)).map(|i| index[i].2)
  }
}

impl Deref for PartialGroups {
  type Target = [PartialGroup];

  fn deref(&self) -> &[PartialGroup] {
    &self.groups
  }
}

impl FromIterator<PartialGroup> for PartialGroups {
  fn from_iter<I: IntoIterator<Item = PartialGroup>>(groups: I) -> Self {
    let groups = groups.into_iter().collect_vec();
    let mut index = groups
      .iter()
      .enumerate()
      .flat_map(|(i, g)| g.ranges.iter().map(move |&(a, b)| (a, b, i)))
      .collect_vec();
    index.sort_unstable();
    debug_assert!(index.is_sorted_by(|a, b| a.1 <= b.0));
    Self {
      groups,
      index: (!index.is_empty()).then(|| index.into()),
    }
  }
}

#[derive(Clone, Debug, Default)]
pub struct FixedProfiles {
  entries: SmallVec<[FixedProfile; INLINE_STATES]>,
}

impl FixedProfiles {
  pub(crate) fn get(&self, state: AsciiChar) -> Option<&FixedProfile> {
    let index = self.entries.partition_point(|entry| entry.state < state);
    self.entries.get(index).filter(|entry| entry.state == state)
  }

  pub(crate) fn insert(&mut self, state: AsciiChar, count: usize, dis: SiteProfile) {
    let entry = FixedProfile { state, count, dis };
    if self.entries.last().is_none_or(|last| last.state < state) {
      self.entries.push(entry);
      return;
    }
    match self.entries.binary_search_by_key(&state, |entry| entry.state) {
      Ok(index) => self.entries[index] = entry,
      Err(index) => self.entries.insert(index, entry),
    }
  }

  pub(crate) fn iter(&self) -> impl Iterator<Item = &FixedProfile> {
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
        .map(|entry| FixedProfile {
          state: entry.state,
          count: entry.count,
          dis: transform(&entry.dis),
        })
        .collect(),
    }
  }
}

impl Index<AsciiChar> for FixedProfiles {
  type Output = FixedProfile;

  #[expect(
    clippy::expect_used,
    reason = "a state without a fixed profile is a programming error, as an absent key is for a map index"
  )]
  fn index(&self, state: AsciiChar) -> &FixedProfile {
    self.get(state).expect("state has no fixed profile")
  }
}

#[derive(Clone, Debug)]
pub struct FixedProfile {
  pub(crate) state: AsciiChar,
  pub(crate) count: usize,
  pub(crate) dis: SiteProfile,
}

impl FixedProfile {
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
    let SeqObservation {
      unknown,
      gaps,
      non_char,
      composition,
      fitch,
    } = observe_seq(&seq, alphabet);
    Self {
      seq: FitchSeqInfo {
        unknown,
        gaps,
        non_char,
        composition,
        sequence: seq,
        fitch,
      },
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FitchSeqInfo {
  pub(crate) unknown: Vec<(usize, usize)>,
  pub(crate) gaps: Vec<(usize, usize)>,
  pub(crate) non_char: Vec<(usize, usize)>,
  pub(crate) composition: Composition,
  pub(crate) sequence: Seq,
  pub(crate) fitch: FitchSeqDistribution,
}

#[derive(Clone, Copy, Debug)]
pub struct VarPos<'a> {
  pub(crate) dis: &'a [f64],
  pub(crate) state: AsciiChar,
}

fn observe_seq(seq: &Seq, alphabet: &Alphabet) -> SeqObservation {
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
  let non_char = range_union(&[unknown.clone(), gaps.clone()]);
  SeqObservation {
    unknown,
    gaps,
    non_char,
    composition: Composition::with_seq(seq, alphabet),
    fitch: FitchSeqDistribution {
      variable: variable.into_iter().collect(),
      variable_indel: BTreeSet::new(),
      chosen_state: btreemap! {},
    },
  }
}

struct SeqObservation {
  unknown: Vec<(usize, usize)>,
  gaps: Vec<(usize, usize)>,
  non_char: Vec<(usize, usize)>,
  composition: Composition,
  fitch: FitchSeqDistribution,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FitchSeqDistribution {
  pub(crate) variable: BTreeMap<usize, StateSet>,

  pub(crate) variable_indel: BTreeSet<(usize, usize)>,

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
