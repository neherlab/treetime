use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::MarginalNodeState;
use crate::partition::marginal::sparse::globally_missing::{GloballyMissing, SitePosterior};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use crate::seq::indel::InDel;
use crate::seq::mutation::{Sub, compose_substitutions};
use eyre::Report;
use itertools::Itertools;
use maplit::btreemap;
use ndarray::aview1;
use smallvec::SmallVec;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Deref, Index};
use std::sync::Arc;
use treetime_primitives::{AsciiChar, AsciiTable, LogLh, Seq, StateSet, seq};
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

#[derive(Clone, Debug)]
pub struct SparseNodeState {
  pub(crate) sequence: Arc<Seq>,
  pub(crate) profile: SparseSeqDistribution,
  pub(crate) globally_missing: Arc<GloballyMissing>,
  /// Posteriors at the unlisted sites where the node's subtree has no data, outside the sites without data anywhere:
  /// the parent's posterior carried down the edge, shared by the sites of a group that inherit the same Fitch state.
  /// The counts of the profiles are those of the parent's.
  pub(crate) outside: PartialGroups,
}

impl SparseNodeState {
  pub(crate) fn new(sequence: Arc<Seq>) -> Self {
    Self {
      sequence,
      profile: SparseSeqDistribution::default(),
      globally_missing: Arc::default(),
      outside: PartialGroups::default(),
    }
  }

  pub(crate) fn empty() -> Self {
    Self::new(Arc::new(seq![]))
  }

  pub fn leaf(seq: &Seq) -> Self {
    Self::new(Arc::new(seq.to_owned()))
  }

  /// The posteriors of the node's own sites, in order of site: its listed sites, the sites without data anywhere, and
  /// the sites without data in its subtree, whose profile its Fitch sequence `sequence` selects
  pub(crate) fn posteriors<'a>(&'a self, sequence: &'a Seq) -> impl Iterator<Item = (usize, SitePosterior<'a>)> + 'a {
    let outside = self.outside.sorted_ranges().flat_map(move |(start, end, group)| {
      (start..end).filter_map(move |pos| {
        let fixed = group.fixed.get(sequence[pos])?;
        Some((
          pos,
          VarPos {
            dis: &fixed.dis,
            state: fixed.state,
          },
        ))
      })
    });
    let listed = self.profile.variable.iter().map(|(&pos, var)| (pos, var));
    self
      .globally_missing
      .merge_into(listed.merge_by(outside, |a, b| a.0 <= b.0))
  }

  /// The posterior of the node's own at `pos`, where its Fitch state is `state`: that of a site without data anywhere,
  /// its listed entry, or that of a site without data in its subtree, which `state` selects
  pub(crate) fn own_posterior_at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self
      .globally_missing
      .get(pos)
      .or_else(|| self.profile.variable.get(pos))
      .or_else(|| self.outside_at(pos, state))
  }

  /// The posterior of the node at `pos`, where its Fitch state is `state`: its own, or else the shared profile of
  /// `state` in the partial group of the site or in the default profiles
  pub(crate) fn posterior_at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    self.own_posterior_at(pos, state).or_else(|| {
      self.profile.fixed_at(pos, state).map(|fixed| VarPos {
        dis: &fixed.dis,
        state: fixed.state,
      })
    })
  }

  /// The most likely state of the node at `pos` where it has a posterior of its own, and else its Fitch state `state`
  pub(crate) fn map_state(&self, pos: usize, state: AsciiChar, alphabet: &Alphabet) -> AsciiChar {
    self.own_posterior_at(pos, state).map_or(state, |posterior| {
      alphabet.char(most_likely_state(&aview1(posterior.dis)).unwrap_or(0))
    })
  }

  /// The posterior at `pos` where the node's subtree has no data and its Fitch state is `state`
  pub(crate) fn outside_at(&self, pos: usize, state: AsciiChar) -> Option<VarPos<'_>> {
    let group = self.outside.group_at(pos)?;
    self.outside[group].fixed.get(state).map(|fixed| VarPos {
      dis: &fixed.dis,
      state: fixed.state,
    })
  }
}

impl MarginalNodeState for SparseNodeState {
  fn log_lh(&self) -> LogLh {
    self.profile.log_lh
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
  pub(crate) child_no_data: Vec<(usize, usize)>,
}

#[derive(Clone, Default, Debug)]
pub struct SparseEdgeForward {
  pub(crate) msg_to_child: SparseSeqDistribution,

  pub(crate) msg_from_parent: SparseSeqDistribution,
}

#[derive(Clone, Debug, Default)]
pub struct SparseSeqDistribution {
  pub(crate) variable: VarPosMap,

  pub(crate) fixed: FixedProfiles,

  pub(crate) log_lh: LogLh,

  /// Shared profiles of the unlisted sites where some children of the node have no data, one group per set of
  /// children: their profile is the product over the children with data only. The ranges of the groups are disjoint.
  pub(crate) partial: PartialGroups,
}

impl SparseSeqDistribution {
  /// Index of the partial group whose ranges hold the site
  pub(crate) fn group_at(&self, pos: usize) -> Option<usize> {
    self.partial.group_at(pos)
  }

  /// Shared profiles of an unlisted site: those of its partial group, or else the default ones
  pub(crate) fn fixed_profiles_at(&self, pos: usize) -> &FixedProfiles {
    self
      .group_at(pos)
      .map_or(&self.fixed, |index| &self.partial[index].fixed)
  }

  /// Shared profile of an unlisted site of the state
  pub(crate) fn fixed_at(&self, pos: usize, state: AsciiChar) -> Option<&FixedProfile> {
    self.fixed_profiles_at(pos).get(state)
  }

  /// Profile of a site of the state: its listed entry, or else its shared profile
  pub(crate) fn profile_at(&self, pos: usize, state: AsciiChar) -> Option<&[f64]> {
    self
      .variable
      .get(pos)
      .map(|site| site.dis)
      .or_else(|| self.fixed_at(pos, state).map(|fixed| fixed.dis.as_slice()))
  }

  /// Shared profiles of the unlisted sites of an edge, paired by state, with the number of sites of each pair: those
  /// of this message to the child, whose counts the pairs keep, against the default profiles of the message to the
  /// parent. The partial groups of the message to the parent take their sites from the default sites of this message,
  /// and overlaps of the groups of the two messages are ignored.
  pub(crate) fn fixed_pairs<'a>(
    &'a self,
    subtree: &'a Self,
    child_state: impl Fn(usize, AsciiChar) -> AsciiChar,
  ) -> Vec<FixedPair<'a>> {
    let mut pairs = Vec::with_capacity(self.fixed.len() * (1 + self.partial.len() + subtree.partial.len()));
    // Sites of the subtree groups that the outside groups already hold
    let mut taken: Vec<BTreeMap<AsciiChar, usize>> = vec![BTreeMap::new(); subtree.partial.len()];
    for (index, group) in self.partial.iter().enumerate() {
      let start = group.ranges.first().map(|&(start, _)| start);
      let subtree_group = start.and_then(|start| subtree.group_at(start));
      let subtree_fixed = start.map_or(&subtree.fixed, |start| subtree.fixed_profiles_at(start));
      for fixed in group.fixed.iter() {
        if let Some(child) = subtree_fixed.get(fixed.state) {
          let count = fixed
            .count
            .saturating_sub(listed_by(subtree, self, &group.ranges, fixed.state, |_, label| label));
          if let Some(subtree_group) = subtree_group {
            *taken[subtree_group].entry(fixed.state).or_default() += count;
          }
          pairs.push(FixedPair {
            state: fixed.state,
            count,
            outside: &fixed.dis,
            subtree: &child.dis,
            group: PairGroup::Outside(index),
          });
        }
      }
    }
    for fixed in self.fixed.iter() {
      let Some(child) = subtree.fixed.get(fixed.state) else {
        continue;
      };
      let mut remaining = fixed.count;
      for (index, group) in subtree.partial.iter().enumerate() {
        if let Some(child_group) = group.fixed.get(fixed.state) {
          let available =
            (child_group
              .count
              .saturating_sub(listed_by(self, subtree, &group.ranges, fixed.state, &child_state)))
            .saturating_sub(taken[index].get(&fixed.state).copied().unwrap_or(0));
          let count = available.min(remaining);
          remaining -= count;
          pairs.push(FixedPair {
            state: fixed.state,
            count,
            outside: &fixed.dis,
            subtree: &child_group.dis,
            group: PairGroup::Subtree(index),
          });
        }
      }
      pairs.push(FixedPair {
        state: fixed.state,
        count: remaining,
        outside: &fixed.dis,
        subtree: &child.dis,
        group: PairGroup::Default,
      });
    }
    pairs
  }

  /// Index in `pairs` (from `fixed_pairs` of this message and `subtree`) of the pair that holds an unlisted site
  pub(crate) fn pair_of(
    pairs: &[FixedPair<'_>],
    outside: &Self,
    subtree: &Self,
    pos: usize,
    state: AsciiChar,
  ) -> Option<usize> {
    let group = match (outside.group_at(pos), subtree.group_at(pos)) {
      (Some(index), _) => PairGroup::Outside(index),
      (None, Some(index)) => PairGroup::Subtree(index),
      (None, None) => PairGroup::Default,
    };
    let find = |group: PairGroup| pairs.iter().position(|pair| pair.state == state && pair.group == group);
    find(group).or_else(|| find(PairGroup::Default))
  }
}

/// Sites in `ranges` that `other` lists and `own` does not, and whose state in `own` (from the position and the label
/// in `other`) is `state`: the counts of the groups of `own` hold them
fn listed_by(
  other: &SparseSeqDistribution,
  own: &SparseSeqDistribution,
  ranges: &[(usize, usize)],
  state: AsciiChar,
  own_state: impl Fn(usize, AsciiChar) -> AsciiChar,
) -> usize {
  ranges
    .iter()
    .flat_map(|&(start, end)| other.variable.in_range(start, end))
    .filter(|&(pos, label)| !own.variable.contains_key(pos) && own_state(pos, label) == state)
    .count()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PairGroup {
  Default,
  Outside(usize),
  Subtree(usize),
}

#[derive(Clone, Debug)]
pub(crate) struct FixedPair<'a> {
  pub(crate) state: AsciiChar,
  pub(crate) count: usize,
  pub(crate) outside: &'a [f64],
  pub(crate) subtree: &'a [f64],
  pub(crate) group: PairGroup,
}

#[derive(Clone, Debug, Default)]
pub struct PartialGroup {
  pub(crate) ranges: Vec<(usize, usize)>,
  pub(crate) fixed: FixedProfiles,
}

/// The partial groups of a message, with their ranges sorted by start for the lookup of the group of a site
#[derive(Clone, Debug, Default)]
pub struct PartialGroups {
  groups: Vec<PartialGroup>,
  /// Start, end and group index of every range of the groups, sorted by start; the ranges are disjoint
  index: Vec<(usize, usize, usize)>,
}

impl PartialGroups {
  pub(crate) fn push(&mut self, group: PartialGroup) {
    let index = self.groups.len();
    self
      .index
      .extend(group.ranges.iter().map(|&(start, end)| (start, end, index)));
    self.index.sort_unstable();
    self.groups.push(group);
  }

  /// The ranges of all groups in order of site, with their group
  pub(crate) fn sorted_ranges(&self) -> impl Iterator<Item = (usize, usize, &PartialGroup)> {
    self
      .index
      .iter()
      .map(|&(start, end, group)| (start, end, &self.groups[group]))
  }

  /// Index of the group whose ranges hold the site
  pub(crate) fn group_at(&self, pos: usize) -> Option<usize> {
    range_position(&self.index, pos, |&(start, end, _)| (start, end)).map(|i| self.index[i].2)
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
    let mut partial = Self::default();
    for group in groups {
      partial.push(group);
    }
    partial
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
