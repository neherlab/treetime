//! Reference walk for a subtree cut with independent insertion origins. The immutable
//! reconstruction supplies the side of each edge away from the cut. Rebuild
//! the other side from fresh inputs or replace its one changed factor.
mod breakdown;
mod deletion_tests;
mod extension;
mod history;
mod locality_tests;
mod measure;
mod search;
use super::super::alignment_indels::compose_edge_edits;
use super::super::candidate_sites::{Candidate, CandidateSites};
use super::super::counts::FitchCounts;
use super::super::edge_profiles::visit_edge_profiles;
use super::super::layout::{Layout, group_specs};
use super::super::message::{combine_messages, is_close_profile, propagate_inherited};
use super::super::path_states::PathStates;
use super::prune::{Coverage, Prune, Suppression};
use super::{Placement, Split, Transitions};
use crate::cancel::Cancel;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::storage::sparse::SparseEdgeObs;
use crate::partition::storage::sparse::{FixedProfile, FixedProfiles, SiteProfile, SparseSeqDistribution};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::indel::{InDel, sort_indels};
use crate::seq::mutation::Sub;
use eyre::{OptionExt, Report, ensure};
use std::collections::BTreeMap;
use std::rc::Rc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::TreeSchedule;
use treetime_primitives::AsciiChar;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::interval::range_union::range_union;

// The reference is the current node. Crossing the same edge backwards
// restores the map, including substitutions that cancelled on the way out.
#[derive(Clone, Default)]
struct Changes {
  whole: Option<SparseEdgeObs>,
  subs: BTreeMap<usize, Sub>,
  // Oriented from the current reference to the detached root. Preserve
  // the letters while the path is in a gap, even across several edges.
  indels: Vec<InDel>,
}

impl Changes {
  fn cross(&mut self, subs: &[Sub], down: bool) -> Result<(), Report> {
    for sub in subs {
      let pos = sub.pos();
      let (from, to) = if down {
        (sub.reff(), sub.qry())
      } else {
        (sub.qry(), sub.reff())
      };
      let detached = if let Some(old) = self.subs.remove(&pos) {
        ensure!(old.reff() == from, "Discontinuous Fitch path at site {pos}");
        old.qry()
      } else {
        from
      };
      if to != detached {
        self.subs.insert(pos, Sub::new(to, pos, detached)?);
      }
    }
    Ok(())
  }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Method {
  Fresh,
  Replace,
}

// Avoid amplification of near-zero entries. A failed check chooses a
// fresh product for the whole frame. This is a comparison threshold,
// not a guarantee that a previously folded product can be recovered.
fn reciprocal(message: &SparseSeqDistribution) -> Option<SparseSeqDistribution> {
  let unsafe_row = |row: &[f64]| row.iter().any(|&v| !v.is_finite() || v <= f64::EPSILON);
  if message
    .fixed
    .iter()
    .chain(message.partial.iter().flat_map(|g| g.fixed.iter()))
    .any(|row| unsafe_row(&row.dis))
  {
    return None;
  }
  let invert = |row: &[f64]| -> SiteProfile { row.iter().map(|v| v.recip()).collect() };
  let mut variable = VarPosMap::with_capacity(message.variable.len());
  for (&pos, site) in &message.variable {
    if unsafe_row(site.dis) {
      return None;
    }
    variable.insert(pos, site.state, &invert(site.dis));
  }
  Some(SparseSeqDistribution {
    log_lh: treetime_primitives::LogLh::new(-message.log_lh),
    variable,
    fixed: message.fixed.map_dis(|row| invert(row)),
    partial: message
      .partial
      .map_fixed(|group| group.fixed.map_dis(|row| invert(row))),
  })
}

// At an unknown child the product excluding that child is the pruned
// posterior on these ranges. Keep its reference and edits even when
// subsequent edges change the current reference.
struct Source {
  key: GraphNodeKey,
  posterior: SparseSeqDistribution,
  changes: Vec<Sub>,
}

#[derive(Clone)]
struct Recovery {
  ranges: Rc<[(usize, usize)]>,
  source: Rc<Source>,
  distance: f64,
}

impl Recovery {
  fn new(key: GraphNodeKey, posterior: SparseSeqDistribution, ranges: Vec<(usize, usize)>, path: &Changes) -> Self {
    let changes = ranges
      .iter()
      .flat_map(|&(lo, hi)| path.subs.range(lo..hi).map(|(_, s)| s.clone()))
      .collect();
    Self {
      ranges: ranges.into(),
      distance: 0.,
      source: Rc::new(Source {
        key,
        posterior,
        changes,
      }),
    }
  }
}

struct Frame<'a> {
  // On the way up the child on the cut side may have lost evidence.
  // Keep the fitted reference domain for the product itself. Where all
  // children are masked its constant likelihood integrates to one.
  incoming_missing: &'a [(usize, usize)],
  recovery: Vec<Recovery>,
  key: GraphNodeKey,
  from: GraphEdgeKey,
  // Absent at a retained fork. Otherwise propagated to key and indexed by the edge's child.
  incoming: Option<SparseSeqDistribution>,
  kind: TrialKind,
  inverse: Option<SparseSeqDistribution>,
  merged_subs: Option<&'a [Sub]>,
  undo: Option<Box<Changes>>,
  next: usize,
}

struct Input<'a> {
  missing: &'a [(usize, usize)],
  message: &'a SparseSeqDistribution,
  subs: &'a [Sub],
  reverse: bool,
}

struct Walk<'a> {
  plan: Option<&'a search::Plan>,
  extension: Option<&'a extension::Extension>,
  member: Option<history::Member<'a>>,
  fit: &'a SparseReconstruction,
  schedule: &'a TreeSchedule<'a>,
  paths: &'a PathStates<'a>,
  counts: &'a FitchCounts,
  lengths: &'a EdgeMap<f64>,
  cancel: &'a dyn Cancel,
  verify: bool,
  method: Method,
  // Fill the locality counters. Off by default: the row census costs
  // the same order as the products it inspects.
  measure: bool,
}

// A fallback reports the method actually used even when its factor
// count happens to equal that of a successful replacement.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum TrialKind {
  Stay,
  Fresh,
  Masked,
  Replaced,
  Fallback,
}

// A row is one stored profile: an explicit position, a default of the
// whole domain, or a default of one partial group. Count rows as they
// are stored and as the positions they represent. A changed default can
// cover many positions and still be one row to recompute, so a share of
// changed rows means nothing without the site weight beside it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Rows {
  rows: [usize; 3],
  sites: [usize; 3],
}

const EXPLICIT: usize = 0;
const DEFAULT: usize = 1;
const PARTIAL: usize = 2;

impl Rows {
  fn count(&mut self, kind: usize, sites: usize) {
    self.rows[kind] += 1;
    self.sites[kind] += sites;
  }

  fn add(&mut self, other: &Self) {
    for kind in 0..3 {
      self.rows[kind] += other.rows[kind];
      self.sites[kind] += other.sites[kind];
    }
  }

  pub(super) fn by_kind(&self) -> ([usize; 3], [usize; 3]) {
    (self.rows, self.sites)
  }

  pub(super) fn total_rows(&self) -> usize {
    self.rows.iter().sum()
  }

  pub(super) fn total_sites(&self) -> usize {
    self.sites.iter().sum()
  }
}

// Compare one recomputed outgoing message with the fitted message it
// replaces, in the same reference, and sort every row into one of three
// outcomes. A row with a counterpart of the same identity and the same
// value is unchanged. A row with no such counterpart, whose positions
// the other message gives the same profile through a default or a group
// of its own, is regrouped: the evidence is the same and only its
// representation moved. Anything else is changed. The comparison uses
// the folding tolerance, the accuracy at which the representation
// itself treats two profiles as one row.
//
// Both directions are inspected, since a row the fit lacks has to be
// built and one the product drops has to be removed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Census {
  pub(super) fitted: Rows,
  pub(super) computed: Rows,
  pub(super) changed: Rows,
  pub(super) regrouped: Rows,
}

impl Census {
  pub(super) fn add(&mut self, other: &Self) {
    self.fitted.add(&other.fitted);
    self.computed.add(&other.computed);
    self.changed.add(&other.changed);
    self.regrouped.add(&other.regrouped);
  }
}

enum Outcome {
  Same,
  Regrouped,
  Changed,
}

// Against the positions of a row, not against its identity: the other
// message may represent them by a default or by a group of its own.
fn against(other: Option<&[f64]>, dis: &[f64]) -> Outcome {
  match other {
    Some(old) if is_close_profile(old, dis) => Outcome::Regrouped,
    _ => Outcome::Changed,
  }
}

// A profile that stands for no position is not a row: the fit keeps
// such entries where folding moved every count elsewhere.
fn live(profiles: &FixedProfiles, state: AsciiChar) -> Option<&FixedProfile> {
  profiles.get(state).filter(|entry| entry.count > 0)
}

fn compare(fitted: &SparseSeqDistribution, computed: &SparseSeqDistribution, census: &mut Census, forward: bool) {
  let (source, other) = if forward {
    (computed, fitted)
  } else {
    (fitted, computed)
  };
  let mut sort = |kind: usize, sites: usize, outcome: Outcome| {
    if forward {
      census.computed.count(kind, sites);
    } else {
      census.fitted.count(kind, sites);
    }
    match outcome {
      Outcome::Same => {},
      Outcome::Regrouped => census.regrouped.count(kind, sites),
      Outcome::Changed => census.changed.count(kind, sites),
    }
  };
  for (&pos, row) in source.variable.iter() {
    let outcome = match other.variable.get(pos) {
      Some(old) if old.state == row.state && is_close_profile(old.dis, row.dis) => Outcome::Same,
      _ => against(other.profile_at(pos, row.state), row.dis),
    };
    sort(EXPLICIT, 1, outcome);
  }
  for entry in source.fixed.iter().filter(|entry| entry.count > 0) {
    let outcome = match live(&other.fixed, entry.state) {
      Some(old) if is_close_profile(&old.dis, &entry.dis) => Outcome::Same,
      Some(_) => Outcome::Changed,
      // A default has no position of its own to compare at.
      None => Outcome::Regrouped,
    };
    sort(DEFAULT, entry.count, outcome);
  }
  for group in source.partial.iter() {
    let same_ranges = other
      .partial
      .iter()
      .position(|old| old.ranges.as_ref() == group.ranges.as_ref())
      .map(|index| &other.partial[index]);
    for entry in group.fixed.iter().filter(|entry| entry.count > 0) {
      let outcome = match same_ranges.and_then(|old| live(&old.fixed, entry.state)) {
        Some(old) if is_close_profile(&old.dis, &entry.dis) => Outcome::Same,
        Some(_) => Outcome::Changed,
        // A shared row stands for the positions of its group that no
        // explicit row claims, so compare it against the other
        // message's shared row there and not against an explicit one.
        None => match group.ranges.first() {
          Some(&(lo, _)) => against(
            other.fixed_at(lo, entry.state).map(|fixed| fixed.dis.as_slice()),
            &entry.dis,
          ),
          None => Outcome::Changed,
        },
      };
      sort(PARTIAL, entry.count, outcome);
    }
  }
}

fn census(fitted: &SparseSeqDistribution, computed: &SparseSeqDistribution) -> Census {
  let mut census = Census::default();
  compare(fitted, computed, &mut census, true);
  compare(fitted, computed, &mut census, false);
  census
}

// Everything a locality measurement needs from one prune. The counters
// below the first four are filled only when the walk measures, since
// the row census costs the same order as the product it inspects and
// would distort the timings taken beside it.
#[derive(Debug, Default)]
pub(super) struct Work {
  frames: BTreeMap<TrialKind, usize>,
  trials: BTreeMap<TrialKind, usize>,
  deletion_seeds: usize,
  ancestor_edges: usize,
  // Edges reached and scored, and the trials they produced by distance.
  edges: usize,
  trials_by_distance: BTreeMap<usize, usize>,
  // Factors entering the outgoing products, the comparison of the two
  // product methods.
  factors: usize,
  // Messages translated into another reference on a downward step.
  translations: usize,
  // The row census of every outgoing message against its fitted
  // counterpart, summed over the walk.
  rows: Census,
  // Peak live scratch, in the units the walk allocates it in.
  peak_frames: usize,
  peak_path_subs: usize,
  peak_recovery: usize,
}

impl Work {
  pub(super) fn merge(&mut self, other: &Self) {
    for (kind, count) in &other.frames {
      *self.frames.entry(*kind).or_default() += count;
    }
    for (kind, count) in &other.trials {
      *self.trials.entry(*kind).or_default() += count;
    }
    for (distance, count) in &other.trials_by_distance {
      *self.trials_by_distance.entry(*distance).or_default() += count;
    }
    self.deletion_seeds += other.deletion_seeds;
    self.ancestor_edges += other.ancestor_edges;
    self.edges += other.edges;
    self.factors += other.factors;
    self.translations += other.translations;
    self.rows.add(&other.rows);
    self.peak_frames = self.peak_frames.max(other.peak_frames);
    self.peak_path_subs = self.peak_path_subs.max(other.peak_path_subs);
    self.peak_recovery = self.peak_recovery.max(other.peak_recovery);
  }

  pub(super) fn counters(&self) -> Counters<'_> {
    Counters(self)
  }
}

pub(super) struct Counters<'a>(&'a Work);

impl Counters<'_> {
  pub(super) fn edges(&self) -> usize {
    self.0.edges
  }

  pub(super) fn trials(&self) -> usize {
    self.0.trials.values().sum()
  }

  pub(super) fn trials_of(&self, kind: TrialKind) -> usize {
    self.0.trials.get(&kind).copied().unwrap_or_default()
  }

  pub(super) fn frames_of(&self, kind: TrialKind) -> usize {
    self.0.frames.get(&kind).copied().unwrap_or_default()
  }

  pub(super) fn trials_by_distance(&self) -> &BTreeMap<usize, usize> {
    &self.0.trials_by_distance
  }

  pub(super) fn factors(&self) -> usize {
    self.0.factors
  }

  pub(super) fn translations(&self) -> usize {
    self.0.translations
  }

  pub(super) fn deletion_seeds(&self) -> usize {
    self.0.deletion_seeds
  }

  pub(super) fn ancestor_edges(&self) -> usize {
    self.0.ancestor_edges
  }

  pub(super) fn rows(&self) -> Census {
    self.0.rows
  }

  pub(super) fn scratch(&self) -> (usize, usize, usize) {
    (self.0.peak_frames, self.0.peak_path_subs, self.0.peak_recovery)
  }
}

struct Cut {
  work: Work,
  detached: GraphNodeKey,
  stem: GraphEdgeKey,
  changes: Changes,
  scratch: Vec<Sub>,
}

struct Step {
  node: GraphNodeKey,
  edge: GraphEdgeKey,
  down: bool,
}

// The two sides of the proposed junction, plus the outside rows that
// replace a missing target message on the ranges each one covers.
#[derive(Clone, Copy)]
struct Join<'a> {
  outside: &'a SparseSeqDistribution,
  below: &'a SparseSeqDistribution,
  recovery: &'a [Recovery],
}

impl Frame<'_> {
  fn next_step(&mut self, schedule: &TreeSchedule<'_>) -> Option<Step> {
    let parent = schedule.parent(self.key);
    loop {
      let slot = self.next;
      self.next += 1;
      let (node, edge, down) = if let (0, Some((node, edge))) = (slot, parent) {
        (node, edge, false)
      } else {
        let &(node, edge) = schedule.children(self.key).get(slot - usize::from(parent.is_some()))?;
        (node, edge, true)
      };
      if edge != self.from {
        return Some(Step { node, edge, down });
      }
    }
  }
}

// The merged edge owns both endpoints. Every other edge owns just
// the vertex reached on crossing it, regardless of the vertex degree.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Approach<'a> {
  Merged(GraphNodeKey),
  Up(&'a [(usize, usize)]),
  Down(&'a [(usize, usize)]),
}

#[derive(Clone, Copy)]
struct Budgets {
  split: f64,
  at_parent: Option<f64>,
  at_child: Option<f64>,
}

struct Trial {
  kind: TrialKind,
  child: GraphNodeKey,
  distance: usize,
  budget: Budgets,
  // Factors in the outgoing product, excluding propagation and reindexing.
  factors: usize,
  // The outgoing message of this step against the fitted one it
  // replaces. Empty unless the walk measures.
  rows: Census,
}

impl Walk<'_> {
  // Composing opposite indels restores letters but can split an old
  // event into two adjacent runs. Save the prior path at those crossings.
  // Pure substitution steps remain reversible without a snapshot.
  fn checkpoint(&self, path: &Changes, edge: GraphEdgeKey) -> Option<Box<Changes>> {
    let changes_events = if let Some(member) = self.member {
      member.has_indels(edge) && path.whole.as_ref().is_some_and(|net| !net.indels.is_empty())
    } else {
      !path.indels.is_empty() && !self.fit.partition.obs_edges[&edge].indels.is_empty()
    };
    changes_events.then(|| Box::new(path.clone()))
  }

  fn restore(
    &self,
    path: &mut Changes,
    edge: GraphEdgeKey,
    down: bool,
    undo: Option<Box<Changes>>,
  ) -> Result<(), Report> {
    if let Some(old) = undo {
      *path = *old;
      return Ok(());
    }
    self.cross(path, edge, down)
  }

  fn cross(&self, path: &mut Changes, edge: GraphEdgeKey, down: bool) -> Result<(), Report> {
    if let Some(member) = &self.member {
      return member.cross(path, edge, down);
    }
    let obs = &self.fit.partition.obs_edges[&edge];
    let subs = self.paths.subs(edge);
    // Ordinary substitutions cannot touch a gap in the current
    // reference. Keep pending insertions intact across those edges.
    if obs.indels.is_empty() && (subs.is_empty() || !path.indels.iter().any(InDel::is_deletion)) {
      return path.cross(subs, down);
    }
    // To express new -> detached, prepend new -> old. Matching an
    // insertion with another insertion leaves just residue differences.
    let mut step = SparseEdgeObs::new(subs.to_vec(), obs.indels.clone());
    sort_indels(&mut step.indels);
    if down {
      step.invert_fitch_subs();
      for event in &mut step.indels {
        event.invert();
      }
    }
    if path.subs.is_empty() && path.indels.is_empty() {
      let (subs, indels) = step.into_parts();
      path.subs = subs.into_iter().map(|s| (s.pos(), s)).collect();
      path.indels = indels;
      return Ok(());
    }
    let tail = SparseEdgeObs::new(path.subs.values().cloned().collect(), std::mem::take(&mut path.indels));
    let (subs, indels) = compose_edge_edits(&step, &tail, &[])?.into_parts();
    path.subs = subs.into_iter().map(|s| (s.pos(), s)).collect();
    path.indels = indels;
    Ok(())
  }

  fn gaps(&self, key: GraphNodeKey) -> &[(usize, usize)] {
    &self.fit.partition.obs_nodes[&key].ranges.gaps
  }

  // Only seed gaps still missing at the target. A reconnected insertion
  // already has a product from merged_outside, even on newly gained rows.
  fn deletion_sources(
    &self,
    child: GraphNodeKey,
    missing: &[(usize, usize)],
    cut: &mut Cut,
  ) -> Result<Vec<Recovery>, Report> {
    if missing.is_empty() || self.gaps(child).is_empty() {
      return Ok(Vec::new());
    }
    let Some((parent, _)) = self.schedule.parent(child) else {
      return Ok(Vec::new());
    };
    let gaps = range_intersection(&[self.gaps(child).to_vec(), missing.to_vec()]);
    let mut pending = range_difference(&gaps, self.missing(cut.detached));
    pending = range_difference(&pending, self.gaps(parent));
    let mut sources = Vec::new();
    if pending.is_empty() {
      return Ok(sources);
    }
    cut.work.deletion_seeds += 1;
    let mut path = cut.changes.clone();
    let mut key = child;
    let mut distance = 0.;
    while !pending.is_empty() {
      self.cancel.check()?;
      let Some((above, edge)) = self.schedule.parent(key) else {
        break;
      };
      cut.work.ancestor_edges += 1;
      if key != child {
        distance += fix_branch_length(self.fit.partition.total_length, self.lengths[&edge]);
      }
      self.cross(&mut path, edge, false)?;
      key = above;
      pending = range_difference(&pending, self.gaps(key));
      let covered = range_difference(&pending, self.missing(key));
      if !covered.is_empty() {
        pending = range_difference(&pending, &covered);
        // The gap blocks the entire child subtree (including the cut),
        // and intervening unknowns contribute no evidence. On these rows
        // the fitted posterior is therefore the outside distribution.
        ensure!(
          range_difference(&covered, self.counts.missing(key)) == covered,
          "Deletion recovery requires a fitted ancestor row"
        );
        let mut source = Recovery::new(key, self.fit.node_states[&key].profile.clone(), covered, &path);
        source.distance = distance;
        sources.push(source);
      }
    }
    Ok(sources)
  }

  // Only an unknown can pass outside evidence on to the next target.
  // A gap terminates it and a covered node supplies its own product.
  fn carry(&self, items: &mut Vec<Recovery>, key: GraphNodeKey) {
    let missing = self.missing(key);
    let gaps = self.gaps(key);
    items.retain_mut(|item| {
      let keep = range_intersection(&[missing.to_vec(), item.ranges.to_vec()]);
      let keep = range_difference(&keep, gaps);
      if keep.is_empty() {
        return false;
      }
      if keep.as_slice() != item.ranges.as_ref() {
        item.ranges = keep.into();
      }
      true
    });
  }

  fn product(&self, key: GraphNodeKey, inputs: &[Input<'_>], prior: bool) -> Result<SparseSeqDistribution, Report> {
    let messages = inputs.iter().map(|input| input.message).collect::<Vec<_>>();
    let exclude = self.missing(key);
    let mut sites = CandidateSites::from_children(inputs.iter().enumerate().map(|(i, input)| {
      let subs = input
        .subs
        .iter()
        .filter(move |s| !range_contains(exclude, s.pos()) && !range_contains(input.missing, s.pos()))
        .map(move |sub| {
          let (state, reference) = if input.reverse {
            (sub.qry(), sub.reff())
          } else {
            (sub.reff(), sub.qry())
          };
          Candidate::substitution(sub.pos(), state, i, reference)
        });
      let rows = input
        .message
        .variable
        .iter()
        .filter(move |&(&pos, _)| !range_contains(exclude, pos))
        .map(move |(&pos, row)| Candidate::explicit(pos, row.state, i));
      (subs, rows)
    }));
    let masks = inputs.iter().map(|input| input.missing).collect::<Vec<_>>();
    sites.fill_missing_references(|i, pos, state| {
      if range_contains(masks[i], pos) {
        self.fit.partition.alphabet.unknown()
      } else {
        state
      }
    });
    let specs = group_specs(&messages, &masks, exclude);
    let groups = self.counts.groups(key, specs, |lo, hi| sites.in_range(lo, hi));
    let alphabet = &self.fit.partition.alphabet;
    let layout = Layout::new(alphabet, self.observed(key), &sites, groups)?;
    combine_messages(&messages, alphabet, prior.then(|| self.fit.gtr.pi()), layout)
  }

  fn propagate(&self, message: &SparseSeqDistribution, t: f64, down: bool) -> SparseSeqDistribution {
    let mut matrix = self
      .fit
      .gtr
      .expQt(fix_branch_length(self.fit.partition.total_length, t));
    if !down {
      matrix.swap_axes(0, 1);
    }
    propagate_inherited(&matrix, message, &[])
  }

  fn frame<'a>(
    &self,
    key: GraphNodeKey,
    from: GraphEdgeKey,
    incoming: Option<SparseSeqDistribution>,
    incoming_missing: &'a [(usize, usize)],
  ) -> Result<Frame<'a>, Report> {
    // A gained domain can now be fully covered while its cached
    // factors still lack rows. Only disable reuse at affected vertices.
    let masked =
      |node| !self.missing(node).is_empty() || self.extension.is_some_and(|extra| extra.domains.contains_key(&node));
    let children = self.schedule.children(key);
    let (kind, inverse) = if self.method == Method::Fresh || children.is_empty() {
      (TrialKind::Fresh, None)
    } else if !incoming_missing.is_empty() || masked(key) || children.iter().any(|&(child, _)| masked(child)) {
      (TrialKind::Masked, None)
    } else {
      let inverse = if self.schedule.parent(key).is_some_and(|(_, edge)| edge == from) {
        reciprocal(&self.propagate(&self.fit.edges.forward[&from].msg_to_child, self.lengths[&from], true))
      } else {
        reciprocal(&self.fit.edges.backward[&from].msg_from_child)
      };
      match inverse {
        Some(value) => (TrialKind::Replaced, Some(value)),
        None => (TrialKind::Fallback, None),
      }
    };
    Ok(Frame {
      incoming_missing,
      recovery: Vec::new(),
      key,
      from,
      incoming,
      kind,
      inverse,
      merged_subs: None,
      undo: None,
      next: 0,
    })
  }

  // Exclude the destination. Only the factor on 'from' has changed.
  fn outgoing(
    &self,
    frame: &Frame<'_>,
    edge: GraphEdgeKey,
    down: bool,
  ) -> Result<(SparseSeqDistribution, usize), Report> {
    let key = frame.key;
    let parent = self.schedule.parent(key);
    if let Some(inverse) = &frame.inverse {
      // Cached outside rows are indexed by the destination child.
      // Both versions of the incoming factor use the same edge labels.
      let (cached, subs) = if down {
        (self.outside(edge), self.paths.subs(edge))
      } else {
        (&self.fit.edges.backward[&edge].msg_to_parent, &[][..])
      };
      let changed = if parent.is_some_and(|(_, up)| up == frame.from) {
        &[][..]
      } else {
        self.paths.subs(frame.from)
      };
      let mut inputs: smallvec::SmallVec<[Input; 3]> = smallvec::smallvec![
        Input {
          missing: &[],
          message: cached,
          subs,
          reverse: false,
        },
        Input {
          missing: &[],
          message: inverse,
          subs: changed,
          reverse: false,
        },
      ];
      // At a retained vertex only divide out the detached stem.
      if let Some(message) = &frame.incoming {
        inputs.push(Input {
          missing: &[],
          message,
          subs: frame.merged_subs.unwrap_or(changed),
          reverse: false,
        });
      }
      return Ok((self.product(key, &inputs, false)?, inputs.len()));
    }
    let mut inputs = Vec::new();
    let above;
    if let Some((_, up)) = parent
      && up != edge
    {
      let message = if up == frame.from {
        frame.incoming.as_ref().ok_or_eyre("Missing incoming parent message")?
      } else {
        above = self.propagate(self.outside(up), self.lengths[&up], true);
        &above
      };
      inputs.push(Input {
        missing: &[],
        message,
        subs: &[],
        reverse: false,
      });
    }
    for &(child, branch) in self.schedule.children(key) {
      if branch == edge {
        continue;
      }
      let message = if branch == frame.from {
        let Some(message) = &frame.incoming else { continue };
        message
      } else {
        &self.fit.edges.backward[&branch].msg_from_child
      };
      inputs.push(Input {
        missing: if branch == frame.from {
          frame.incoming_missing
        } else {
          self.missing(child)
        },
        message,
        subs: if branch == frame.from {
          frame.merged_subs.unwrap_or_else(|| self.paths.subs(branch))
        } else {
          self.paths.subs(branch)
        },
        reverse: false,
      });
    }
    Ok((self.product(key, &inputs, parent.is_none())?, inputs.len()))
  }

  fn reindex(
    &self,
    parent: GraphNodeKey,
    child: GraphNodeKey,
    edge: GraphEdgeKey,
    message: &SparseSeqDistribution,
  ) -> Result<SparseSeqDistribution, Report> {
    let updated;
    let origins = if self.extension.is_some() {
      updated = range_difference(self.missing(parent), self.missing(child));
      &updated
    } else {
      &self.fit.edges.backward[&edge].origins
    };
    self.translate(child, self.paths.subs(edge), message, origins)
  }

  fn translate(
    &self,
    child: GraphNodeKey,
    subs: &[Sub],
    message: &SparseSeqDistribution,
    origins: &[(usize, usize)],
  ) -> Result<SparseSeqDistribution, Report> {
    let inherited = Input {
      missing: origins,
      message,
      subs,
      reverse: true,
    };
    if origins.is_empty() {
      return self.product(child, &[inherited], false);
    }
    // The parent product has no rows here. Start the independent
    // component with pi, keeping the child's own reference and counts.
    let prior = SparseSeqDistribution {
      fixed: message.fixed.map_dis(|_| self.fit.gtr.pi().iter().copied().collect()),
      ..Default::default()
    };
    let other = range_difference(&[(0, self.fit.partition.length)], origins);
    self.product(
      child,
      &[
        inherited,
        Input {
          message: &prior,
          missing: &other,
          subs: &[],
          reverse: false,
        },
      ],
      false,
    )
  }

  fn merged_outside(
    &self,
    above: GraphNodeKey,
    fork: GraphNodeKey,
    below: GraphNodeKey,
    upper: GraphEdgeKey,
    lower: GraphEdgeKey,
    history: &SparseEdgeObs,
  ) -> Result<SparseSeqDistribution, Report> {
    let original = &self.fit.edges.forward[&upper].msg_to_child;
    let reconnected = range_difference(
      &range_difference(self.gaps(fork), self.gaps(above)),
      self.counts.missing(below),
    );
    if reconnected.is_empty() {
      return self.reindex(fork, below, lower, original);
    }
    // A deletion followed by an insertion disappears on suppression.
    // The old outside at the fork had no rows on this interval. The
    // parent's posterior there is independent of the entire fork.
    let outside = self.excluding(above, upper)?;
    let origins = range_difference(self.missing(above), self.missing(below));
    self.translate(below, history.fitch_subs(), &outside, &origins)
  }

  // Compare whole events in the parent's reference. Partial overlaps
  // stay on the two separate branches. Different letters within a
  // matching insertion are handled by the explicit substitution rows.
  fn junction(&self, parent: GraphNodeKey, edge: GraphEdgeKey, path: &Changes) -> Result<Vec<(usize, usize)>, Report> {
    let gaps = self.gaps(parent);
    let target = &self.fit.partition.obs_edges[&edge].indels;
    if target.is_empty() || path.indels.is_empty() {
      return Ok(gaps.to_vec());
    }
    let shared = if let Some(member) = self.member {
      member.shared(edge, path)?
    } else {
      history::shared_events(target, &path.indels)
    };
    let (deletions, insertions): (Vec<_>, Vec<_>) = shared.iter().partition(|event| event.is_deletion());
    let lost = deletions.iter().map(|event| event.range).collect();
    let gained = insertions.iter().map(|event| event.range).collect::<Vec<_>>();
    Ok(range_union(&[range_difference(gaps, &gained), lost]))
  }

  fn score(
    &self,
    cut: &mut Cut,
    child: GraphNodeKey,
    split: Split,
    approach: Approach<'_>,
    join: Join<'_>,
  ) -> Result<Budgets, Report> {
    let Join {
      outside,
      below,
      recovery,
    } = join;
    cut.scratch.clear();
    cut.scratch.extend(cut.changes.subs.values().cloned());
    let detached_seq = self.paths.node(cut.detached);
    let placement = Placement {
      alphabet: &self.fit.partition.alphabet,
      counts: self.counts,
      child,
      sequence: &self.paths.raw_node(child),
      outside,
      below,
      detached: &self.fit.edges.backward[&cut.stem].msg_to_parent,
      detached_missing: self.counts.missing(cut.detached),
      junction_gaps: &[],
      changes: &cut.scratch,
      verify_against: self.verify.then_some(&detached_seq),
    };
    let (parent, edge) = self.schedule.parent(child).ok_or_eyre("Missing target parent")?;
    let evaluate = |split: Split, junction_gaps: &[(usize, usize)], kind| {
      let split = if let Some(plan) = self.plan {
        plan.next(split, kind, || {
          // The two endpoints of the merged edge are always eligible.
          if kind == search::Kind::Stay {
            search::stem_cost(self, cut.stem)
          } else if matches!(approach, Approach::Merged(_)) {
            Default::default()
          } else {
            search::counts(self, cut, child, edge, junction_gaps, kind)
          }
        })
      } else {
        split
      };
      let placement = Placement {
        junction_gaps,
        ..placement
      };
      placement.validate(self.fit.partition.length, self.missing(child))?;
      let transitions = Transitions::new(&self.fit.gtr, self.fit.partition.total_length, split);
      let total = self.budget(&placement, &transitions, recovery)?;
      if let Some(trace) = self.plan.and_then(search::Plan::trace) {
        trace.record(self, cut.detached, child, junction_gaps, total, |include| {
          let missing = range_difference(&[(0, self.fit.partition.length)], include);
          let masked = Placement {
            detached_missing: &missing,
            ..placement
          };
          let mut selected = recovery.to_vec();
          for item in &mut selected {
            item.ranges = range_intersection(&[item.ranges.to_vec(), include.to_vec()]).into();
          }
          self.budget(&masked, &transitions, &selected)
        })?;
      }
      Ok::<_, Report>(total)
    };
    // Keep physical zeros. Transitions applies the production floor to
    // each segment, so two representations of a vertex can differ.
    // Preserve the actual fork for the stay. At a new insertion
    // shared with S the interior junction carries the inserted residues.
    let child_gaps = self.gaps(child);
    let (parent_gaps, junction_gaps) = match approach {
      Approach::Merged(above) => (self.gaps(above), self.gaps(parent)),
      Approach::Up(gaps) | Approach::Down(gaps) => (self.gaps(parent), gaps),
    };
    let budget = evaluate(
      split,
      junction_gaps,
      if matches!(approach, Approach::Merged(_)) {
        search::Kind::Stay
      } else {
        search::Kind::Interior
      },
    )?;
    let at_parent = (!matches!(approach, Approach::Down(_)) && split.upper > 0.)
      .then(|| {
        evaluate(
          Split {
            upper: 0.,
            lower: split.original,
            ..split
          },
          parent_gaps,
          search::Kind::Parent,
        )
      })
      .transpose()?;
    let at_child =
      (!matches!(approach, Approach::Up(_)) && split.lower > 0. && !self.schedule.children(child).is_empty())
        .then(|| {
          evaluate(
            Split {
              upper: split.original,
              lower: 0.,
              ..split
            },
            child_gaps,
            search::Kind::Child,
          )
        })
        .transpose()?;
    Ok(Budgets {
      split: budget,
      at_parent,
      at_child,
    })
  }

  fn budget(
    &self,
    placement: &Placement<'_>,
    transitions: &Transitions<'_>,
    recovery: &[Recovery],
  ) -> Result<f64, Report> {
    let child = placement.child;
    let missing = self.missing(child);
    let mut score = placement.inherited(transitions, missing, self.observed(child))?;
    for item in recovery {
      let ranges = range_difference(&item.ranges, placement.junction_gaps);
      if ranges.is_empty() {
        continue;
      }
      let src = &item.source;
      let join = transitions.recovered_join(&self.fit.gtr, item.distance);
      let recovered = Placement {
        changes: &src.changes,
        ..*placement
      };
      score += recovered.recovered(
        src.key,
        &self.paths.raw_node(src.key),
        &src.posterior,
        &ranges,
        &join,
        transitions.pi,
      )?;
    }
    // If no surviving component has evidence the independent prior cancels.
    Ok(score)
  }

  fn census(&self, work: &mut Work, fitted: &SparseSeqDistribution, computed: &SparseSeqDistribution) -> Census {
    if !self.measure {
      return Census::default();
    }
    let rows = census(fitted, computed);
    work.rows.add(&rows);
    rows
  }

  // Score in the target child's reference. On return the path is at
  // the far endpoint, ready to propagate or reverse the step.
  fn step(
    &self,
    cut: &mut Cut,
    frame: &Frame<'_>,
    step: &Step,
    distance: usize,
  ) -> Result<(Trial, SparseSeqDistribution, Vec<Recovery>), Report> {
    let Step { node, edge, down } = *step;
    let mut recovery = frame.recovery.clone();
    let t = self.lengths[&edge];
    let split = Split {
      original: t,
      upper: t / 2.,
      lower: t / 2.,
      pendant: self.lengths[&cut.stem],
    };
    let (product, factors) = self.outgoing(frame, edge, down)?;
    let kind = frame.kind;
    let rows;
    let (child, budget, message) = if down {
      let outside = self.reindex(frame.key, node, edge, &product)?;
      cut.work.translations += 1;
      rows = self.census(&mut cut.work, self.outside(edge), &outside);
      let ranges = range_difference(self.missing(node), self.missing(frame.key));
      let ranges = range_difference(&ranges, self.counts.missing(cut.detached));
      if !ranges.is_empty() {
        recovery.push(Recovery::new(frame.key, product, ranges, &cut.changes));
      }
      let junction = self.junction(frame.key, edge, &cut.changes)?;
      self.cross(&mut cut.changes, edge, true)?;
      let budget = self.score(
        cut,
        node,
        split,
        Approach::Down(&junction),
        Join {
          outside: &outside,
          below: &self.fit.edges.backward[&edge].msg_to_parent,
          recovery: &recovery,
        },
      )?;
      self.carry(&mut recovery, node);
      (node, budget, outside)
    } else {
      for item in &mut recovery {
        item.distance = (item.distance - fix_branch_length(self.fit.partition.total_length, t)).max(0.);
      }
      rows = self.census(&mut cut.work, &self.fit.edges.backward[&edge].msg_to_parent, &product);
      recovery.extend(self.deletion_sources(frame.key, self.missing(frame.key), cut)?);
      let junction = if self.fit.partition.obs_edges[&edge].indels.is_empty() {
        self.gaps(node).to_vec()
      } else {
        let mut parent = cut.changes.clone();
        self.cross(&mut parent, edge, false)?;
        self.junction(node, edge, &parent)?
      };
      let budget = self.score(
        cut,
        frame.key,
        split,
        Approach::Up(&junction),
        Join {
          outside: self.outside(edge),
          below: &product,
          recovery: &recovery,
        },
      )?;
      self.carry(&mut recovery, node);
      self.cross(&mut cut.changes, edge, false)?;
      (frame.key, budget, product)
    };
    Ok((
      Trial {
        kind,
        child,
        distance,
        budget,
        factors,
        rows,
      },
      message,
      recovery,
    ))
  }

  // Popping the initial frame restores the fork's reference after a
  // binary cut, or the detached reference after a retained fork.
  fn explore<'a>(
    &self,
    cut: &mut Cut,
    coverage: &'a Coverage<'_>,
    first: Frame<'a>,
    radius: usize,
    visit: &mut impl FnMut(Trial) -> Result<(), Report>,
  ) -> Result<(), Report> {
    let mut stack = vec![first];
    while !stack.is_empty() {
      self.cancel.check()?;
      let distance = stack.len();
      let frame = stack.last_mut().unwrap();
      let first = frame.next == 0;
      let Some(step) = frame.next_step(self.schedule) else {
        let finished = stack.pop().unwrap();
        let entered_down = self
          .schedule
          .parent(finished.key)
          .is_some_and(|(_, edge)| edge == finished.from);
        self.restore(&mut cut.changes, finished.from, !entered_down, finished.undo)?;
        continue;
      };
      let undo = self.checkpoint(&cut.changes, step.edge);
      let (trial, message, mut recovery) = self.step(cut, frame, &step, distance)?;
      if first {
        *cut.work.frames.entry(trial.kind).or_default() += 1;
      }
      *cut.work.trials.entry(trial.kind).or_default() += 1;
      *cut.work.trials_by_distance.entry(distance).or_default() += 1;
      cut.work.edges += 1;
      cut.work.factors += trial.factors;
      cut.work.peak_frames = cut.work.peak_frames.max(distance);
      cut.work.peak_path_subs = cut.work.peak_path_subs.max(cut.changes.subs.len());
      cut.work.peak_recovery = cut.work.peak_recovery.max(recovery.len());
      visit(trial)?;
      self.cancel.check()?;
      if distance < radius {
        let incoming = self.propagate(&message, self.lengths[&step.edge], step.down);
        let missing = if step.down {
          &[][..]
        } else {
          coverage.missing(frame.key)
        };
        let mut next = self.frame(step.node, step.edge, Some(incoming), missing)?;
        if step.down {
          for item in &mut recovery {
            item.distance += fix_branch_length(self.fit.partition.total_length, self.lengths[&step.edge]);
          }
        }
        next.undo = undo;
        next.recovery = recovery;
        stack.push(next);
      } else {
        self.restore(&mut cut.changes, step.edge, !step.down, undo)?;
      }
    }
    Ok(())
  }

  // With the fork retained, the fitted outside on the stem already
  // excludes S. No artificial split or extra floored transition.
  fn retained_stay(&self, stem: GraphEdgeKey, detached: GraphNodeKey, fork: GraphNodeKey) -> Result<Budgets, Report> {
    let mut pendant = self.lengths[&stem];
    if let Some(plan) = self.plan {
      pendant = plan
        .next(
          Split {
            original: 0.,
            upper: 0.,
            lower: 0.,
            pendant,
          },
          search::Kind::Retained,
          || search::stem_cost(self, stem),
        )
        .pendant;
    }
    let forward = &self.fit.edges.forward[&stem];
    let backward = &self.fit.edges.backward[&stem];
    let transition = self
      .fit
      .gtr
      .expQt(fix_branch_length(self.fit.partition.total_length, pendant));
    let mut score = 0.;
    visit_edge_profiles(backward, forward, |pair| {
      score +=
        pair.count.to_f64_exact() * super::join_ratio(pair.outside, pair.subtree, &transition, self.fit.gtr.pi());
    })?;
    ensure!(score.is_finite(), "Undefined retained SPR stay");
    if let Some(trace) = self.plan.and_then(search::Plan::trace) {
      trace.record(self, detached, fork, self.gaps(fork), score, |include| {
        let sequence = self.paths.raw_node(detached);
        let pair = Placement {
          alphabet: &self.fit.partition.alphabet,
          counts: self.counts,
          child: detached,
          sequence: &sequence,
          outside: &forward.msg_to_child,
          below: &backward.msg_to_parent,
          detached: &backward.msg_to_parent,
          detached_missing: &[],
          junction_gaps: &[],
          changes: &[],
          verify_against: None,
        };
        pair.recovered(
          detached,
          &sequence,
          &forward.msg_to_child,
          include,
          &transition,
          self.fit.gtr.pi(),
        )
      })?;
    }
    Ok(Budgets {
      split: score,
      at_parent: None,
      at_child: None,
    })
  }

  // Emit the exact stay first. Other targets use a midpoint split and
  // the original pendant length to isolate topology from length fitting.
  fn visit(
    &self,
    detached: GraphNodeKey,
    radius: usize,
    mut visit: impl FnMut(Trial) -> Result<(), Report>,
  ) -> Result<Work, Report> {
    self.cancel.check()?;
    let prune = Prune::new(self.schedule, detached)?;
    let coverage = prune.coverage(self.fit, self.schedule)?;
    let extra = self.extend(&prune, &coverage)?;
    let walk = Walk {
      extension: (!extra.domains.is_empty()).then_some(&extra),
      ..*self
    };
    walk.visit_cut(detached, radius, prune, &coverage, &mut visit)
  }

  fn visit_cut(
    &self,
    detached: GraphNodeKey,
    radius: usize,
    prune: Prune,
    coverage: &Coverage<'_>,
    visit: &mut impl FnMut(Trial) -> Result<(), Report>,
  ) -> Result<Work, Report> {
    let Prune { fork, stem, suppressed } = prune;
    let mut cut = Cut {
      work: Work::default(),
      detached,
      stem,
      changes: Changes::default(),
      scratch: Vec::new(),
    };
    self.cross(&mut cut.changes, stem, false)?;
    let Some(Suppression {
      above,
      upper,
      below,
      lower,
    }) = suppressed
    else {
      visit(Trial {
        kind: TrialKind::Stay,
        child: fork,
        distance: 0,
        factors: 0,
        rows: Census::default(),
        budget: self.retained_stay(stem, detached, fork)?,
      })?;
      self.cancel.check()?;
      if radius == 0 {
        return Ok(cut.work);
      }
      let first = self.frame(fork, stem, None, &[])?;
      self.explore(&mut cut, coverage, first, radius, visit)?;
      return Ok(cut.work);
    };
    let merged = self.lengths[&upper] + self.lengths[&lower];
    let pendant = self.lengths[&stem];
    let local;
    let history = if let Some(edge) = self.member.and_then(|m| m.merged) {
      edge
    } else {
      let pieces = |edge| {
        let mut obs = SparseEdgeObs::new(
          self.paths.subs(edge).to_vec(),
          self.fit.partition.obs_edges[&edge].indels.clone(),
        );
        sort_indels(&mut obs.indels);
        obs
      };
      local = compose_edge_edits(
        &pieces(upper),
        &pieces(lower),
        &self.fit.partition.obs_nodes[&below].ranges.unknown,
      )?;
      &local
    };
    let outside = self.merged_outside(above, fork, below, upper, lower, history)?;
    let subtree = &self.fit.edges.backward[&lower].msg_to_parent;
    // On missing ranges the old upper outside already excludes both
    // the detached subtree and the uninformative sibling. Its rows are
    // indexed by the fork, before crossing the lower edge.
    let missing = self.missing(below);
    let mut upward = self.deletion_sources(fork, missing, &mut cut)?;
    let mut recovery = upward.clone();
    let ranges = range_difference(missing, self.counts.missing(detached));
    let ranges = range_difference(&ranges, self.gaps(fork));
    if !ranges.is_empty() {
      recovery.push(Recovery::new(
        fork,
        self.fit.edges.forward[&upper].msg_to_child.clone(),
        ranges,
        &cut.changes,
      ));
    }
    let undo = self.checkpoint(&cut.changes, lower);
    self.cross(&mut cut.changes, lower, true)?;
    let stay = Split {
      original: merged,
      upper: self.lengths[&upper],
      lower: self.lengths[&lower],
      pendant,
    };
    visit(Trial {
      kind: TrialKind::Stay,
      child: below,
      distance: 0,
      factors: 0,
      rows: Census::default(),
      budget: self.score(
        &mut cut,
        below,
        stay,
        Approach::Merged(above),
        Join {
          outside: &outside,
          below: subtree,
          recovery: &recovery,
        },
      )?,
    })?;
    self.cancel.check()?;
    if radius == 0 {
      return Ok(cut.work);
    }
    let mut first = self.frame(below, lower, Some(self.propagate(&outside, merged, true)), &[])?;
    self.carry(&mut recovery, below);
    for item in &mut recovery {
      item.distance += fix_branch_length(self.fit.partition.total_length, merged);
    }
    first.undo = undo;
    first.recovery = recovery;
    self.explore(&mut cut, coverage, first, radius, visit)?;

    // The incoming message is in the surviving child's reference.
    // The reciprocal (if used) is still in the old fork's reference.
    self.cross(&mut cut.changes, upper, false)?;
    let incoming = self.propagate(subtree, merged, false);
    let mut first = self.frame(above, upper, Some(incoming), missing)?;
    first.merged_subs = Some(history.fitch_subs());
    self.carry(&mut upward, above);
    first.recovery = upward;
    self.explore(&mut cut, coverage, first, radius, visit)?;
    Ok(cut.work)
  }
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::{CancelledError, NoopCancel};
  use crate::test_utils::{find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use std::sync::atomic::{AtomicBool, Ordering};
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;

  #[derive(Default)]
  struct Stop(AtomicBool);

  impl Cancel for Stop {
    fn is_cancelled(&self) -> bool {
      self.0.load(Ordering::Relaxed)
    }
  }

  #[rstest::rstest]
  // Tips A, B and Z form the surviving clade, G and H the detached one.
  #[case::covered(["ACGTACGTACGT", "ACGTTCGTACGA", "ACGTACGTACGT", "ATGTACGTTCGA", "ACGTAGGTTCGA", "GCGTCCGTATGA", "GCGTACGTACGT", "GCGTACGTTCGT", "GCGTACGTTCGA"])]
  #[case::missing(["NNGTACGTNNGT", "NNGTTCGTNNGA", "ACGTACGTACGT", "ATGTACGTTCGA", "ACGTAGGTTCGA", "GCGTCCGTATGA", "GCGTACGTACGT", "GCGTACGTTCGT", "GCGTACGTTCGA"])]
  #[case::two_sources(["NNGTACGTNNGT", "NNGTTCGTNCGA", "ACGTACGTACGT", "ATGTACGTTCGA", "ACGTAGGTTCGA", "GCGTCCGTATGA", "GCGTACGTACGT", "GCGTACGTTCGT", "GCGTACGTTCGA"])]
  #[case::lost_evidence(["NNGTACGTNNGT", "NNGTTCGTNNGA", "NNGTACGTNNGT", "NNGTACGTTCGA", "ANGTAGGTTCGA", "GCGTCCGTATGA", "GCGTACGTACGT", "GCGTACGTTCGT", "GCGTACGTTCGA"])]
  #[case::overlap(["NNGTACGTNNGT", "NNGTTCGTNNGA", "NNGTACGTNNGT", "NNGTACGTTCGA", "ANGTAGGTTCGA", "GCGTCCGTATGA", "GCGTACGTACGT", "GNGTNNGTNCGT", "GNGTNNGTNCGA"])]
  #[case::only_detached(["NNGTACGTNNGT", "NNGTTCGTNNGA", "NNGTACGTNNGT", "NNGTACGTTCGA", "NNGTAGGTTCGA", "NCGTCCGTATGA", "NCGTACGTACGT", "GCGTACGTTCGT", "GCGTACGTTCGA"])]
  #[case::homologous(["A---ACGT--GT", "A---TCGT--GA", "A---ACGT--GT", "ATGTACGTTCGA", "A---AGGTTCGA", "GCGTCCGTATGA", "G---ACGTACGT", "GCGTACGTNCGT", "GCGTACGTTCGA"])]
  #[case::empty_sibling(["NNNNNNNNNNNN", "NNNNNNNNNNNN", "NNNNNNNNNNNN", "ATGTACGTTCGA", "ACGTAGGTTCGA", "GCGTCCGTATGA", "GCGTACGTACGT", "GCGTACGTTCGT", "GCGTACGTTCGA"])]
  fn virtual_binary_cut_matches_every_rebuilt_target(#[case] tips: [&str; 9]) -> Result<(), Report> {
    let [a, b, z, w, d, e, f, g, h] = tips;
    let model = make_nonuniform_gtr()?;
    let detached = "(G:0.13,H:0.08)S";
    let v = "((A:0.1,B:0.1)Y:0.1,Z:0.1)V";
    let u = format!("({v}:0.1,W:0.1)U");
    let p = format!("({u}:0.1,D:0.1)P");
    let remaining = format!("({p}:0.1,E:0.1,F:0.1)R;");
    let original = remaining.replace(&format!("{v}:0.1"), &format!("({v}:0.06,{detached}:0.2)X:0.04"));
    let data = &format!(">A\n{a}\n>B\n{b}\n>Z\n{z}\n>W\n{w}\n>D\n{d}\n>E\n{e}\n>F\n{f}\n");
    let evidence = &format!(">G\n{g}\n>H\n{h}\n");
    let combined = format!("{data}{evidence}");
    use crate::test_utils::{GapModel, nuc_records, run_dense_marginal_with_newick, run_sparse_gap_model};
    let parsed = nwk_read(original.as_bytes())?;
    let records = nuc_records(&combined)?;
    let (original_lh, fit) = run_sparse_gap_model(
      &parsed.graph,
      &parsed.branch_lengths,
      &parsed.names,
      &records,
      model.clone(),
      GapModel::Missing,
    )?;
    let dense = |tree: &str, alignment: &str| -> Result<f64, Report> {
      Ok(run_dense_marginal_with_newick(tree, &alignment.replace('-', "N"), &model)?.0)
    };
    assert!((original_lh - dense(&original, &combined)?).abs() < 1e-9);
    assert!(fit.partition.obs_edges.values().all(|edge| edge.indels.is_empty()));
    let forest = dense(&remaining, data)? + dense(&format!("{detached};"), evidence)?;
    let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
    let paths = PathStates::new(&fit.partition, schedule.schedule())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let key = |name| find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
    let walk = Walk {
      plan: None,
      extension: None,
      member: None,
      fit: &fit,
      schedule: &schedule,
      paths: &paths,
      counts: fit.counts.as_ref().unwrap(),
      lengths: &lengths,
      cancel: &NoopCancel,
      verify: true,
      method: Method::Fresh,
      measure: false,
    };
    let targets = [
      ("V", v, 0),
      ("A", "A", 2),
      ("B", "B", 2),
      ("Y", "(A:0.1,B:0.1)Y", 1),
      ("Z", "Z", 1),
      ("W", "W", 1),
      ("U", u.as_str(), 1),
      ("D", "D", 2),
      ("P", p.as_str(), 2),
      ("E", "E", 3),
      ("F", "F", 3),
    ];
    let mut expected = Vec::new();
    for (name, target, distance) in targets {
      let rebuild = |upper: f64, lower: f64| -> Result<f64, Report> {
        let joined = remaining.replace(
          &format!("{target}:0.1"),
          &format!("({target}:{lower},{detached}:0.2)J:{upper}"),
        );
        Ok(dense(&joined, &combined)? - forest)
      };
      let budget = Budgets {
        split: if distance == 0 {
          original_lh - forest
        } else {
          rebuild(0.05, 0.05)?
        },
        // U, P and R are first reached going up. V and Y are reached
        // going down. No sibling may score the same vertex again.
        at_parent: matches!(name, "V" | "U" | "P").then(|| rebuild(0., 0.1)).transpose()?,
        at_child: matches!(name, "V" | "Y").then(|| rebuild(0.1, 0.)).transpose()?,
      };
      expected.push((key(name), distance, budget));
    }
    let stop = Stop::default();
    let interrupted = Walk { cancel: &stop, ..walk };
    let mut visited = 0;
    let err = interrupted
      .visit(key("S"), 3, |_| {
        visited += 1;
        stop.0.store(visited == 2, Ordering::Relaxed);
        Ok(())
      })
      .unwrap_err();
    assert!(err.is::<CancelledError>());
    assert_eq!(visited, 2);
    // Reuse the same fitted inputs after cancellation and after every
    // rejection. A radius cutoff must also undo the last crossed edge.
    for method in [Method::Fresh, Method::Replace] {
      let walk = Walk {
        method,
        verify: method == Method::Fresh,
        ..walk
      };
      for radius in [3, 0, 1, 2, 3] {
        let mut pending = expected
          .iter()
          .copied()
          .filter(|(_, d, _)| *d <= radius)
          .collect::<Vec<_>>();
        let mut first = true;
        let mut replaced = false;
        walk.visit(key("S"), radius, |trial| {
          replaced |= trial.kind == TrialKind::Replaced;
          assert_eq!(trial.kind == TrialKind::Stay, first);
          if first {
            assert_eq!(trial.child, key("V"));
            first = false;
          }
          let index = pending
            .iter()
            .position(|(child, _, _)| *child == trial.child)
            .expect("unexpected or duplicate target");
          let (_, distance, budget) = pending.swap_remove(index);
          assert_eq!(trial.distance, distance);
          for (position, actual, expected) in [
            ("split", Some(trial.budget.split), Some(budget.split)),
            ("parent", trial.budget.at_parent, budget.at_parent),
            ("child", trial.budget.at_child, budget.at_child),
          ] {
            assert_eq!(
              actual.is_some(),
              expected.is_some(),
              "{position} on {}",
              &parsed.names[trial.child]
            );
            if let (Some(actual), Some(expected)) = (actual, expected) {
              assert!(
                (actual - expected).abs() < 1e-9,
                "{position} on {} scored {actual} expected {expected}",
                &parsed.names[trial.child]
              );
            }
          }
          Ok(())
        })?;
        assert!(pending.is_empty());
        if method == Method::Replace && radius > 0 && tips.iter().all(|tip| !tip.contains(['N', '-'])) {
          assert!(replaced);
        }
      }
    }
    Ok(())
  }

  #[rstest::rstest]
  #[case::root("R", false)]
  #[case::internal("X", false)]
  #[case::root_missing("R", true)]
  #[case::internal_missing("X", true)]
  fn retained_fork_matches_rebuilds(#[case] fork: &str, #[case] missing: bool) -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let x = "(A:0.1,B:0.1,C:0.1)X";
    let remaining = format!("({x}:0.1,D:0.1,E:0.1,F:0.1)R;");
    let detached = "(G:0.12,H:0.08)S";
    let original = remaining.replace(&format!("){fork}"), &format!(",{detached}:0.2){fork}"));
    let data = if missing {
      ">A\nNNGTACGT\n>B\nNNGTTCGT\n>C\nNNCTACGT\n>D\nNCGTAGGT\n>E\nNCGTCCGT\n>F\nNCGTACGA\n"
    } else {
      ">A\nACGTACGT\n>B\nACGTTCGT\n>C\nACCTACGT\n>D\nTCGTAGGT\n>E\nGCGTCCGT\n>F\nGCGTACGA\n"
    };
    let evidence = if missing {
      ">G\nGTGTNNGT\n>H\nGTGTNNGA\n"
    } else {
      ">G\nGTGTACTT\n>H\nGTGTACGA\n"
    };
    let combined = format!("{data}{evidence}");
    let (original_lh, fit) = run_sparse_marginal_with_newick(&original, &combined, &model)?;
    let forest = run_sparse_marginal_with_newick(&remaining, data, &model)?.0
      + run_sparse_marginal_with_newick(&format!("{detached};"), evidence, &model)?.0;
    let parsed = nwk_read(original.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
    let paths = PathStates::new(&fit.partition, schedule.schedule())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let key = |name| find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
    let mut expected = BTreeMap::new();
    for target in ["A", "B", "C", x, "D", "E", "F"] {
      let rebuild = |upper, lower| -> Result<f64, Report> {
        let joined = remaining.replace(
          &format!("{target}:0.1"),
          &format!("({target}:{lower},{detached}:0.2)J:{upper}"),
        );
        Ok(run_sparse_marginal_with_newick(&joined, &combined, &model)?.0 - forest)
      };
      let endpoint = if target == x {
        Some(if fork == "X" {
          rebuild(0., 0.1)?
        } else {
          rebuild(0.1, 0.)?
        })
      } else {
        None
      };
      let local = if fork == "X" { ["A", "B", "C"] } else { ["D", "E", "F"] };
      let distance = if target == x || local.contains(&target) { 1 } else { 2 };
      expected.insert(
        key(if target == x { "X" } else { target }),
        (distance, rebuild(0.05, 0.05)?, endpoint),
      );
    }
    for method in [Method::Fresh, Method::Replace] {
      let walk = Walk {
        plan: None,
        extension: None,
        member: None,
        fit: &fit,
        schedule: &schedule,
        paths: &paths,
        counts: fit.counts.as_ref().unwrap(),
        lengths: &lengths,
        cancel: &NoopCancel,
        verify: true,
        method,
        measure: false,
      };
      for radius in [0, 1, 2] {
        let mut pending = expected.clone();
        pending.retain(|_, (distance, _, _)| *distance <= radius);
        let mut first = true;
        walk.visit(key("S"), radius, |trial| {
          assert_eq!(trial.kind == TrialKind::Stay, first);
          if first {
            first = false;
            assert_eq!(trial.child, key(fork));
            assert_eq!(trial.distance, 0);
            assert!((trial.budget.split - (original_lh - forest)).abs() < 1e-9);
            assert!(trial.budget.at_parent.is_none() && trial.budget.at_child.is_none());
            return Ok(());
          }
          let (distance, budget, endpoint) = pending.remove(&trial.child).expect("duplicate or unexpected edge");
          assert_eq!(trial.distance, distance);
          assert!((trial.budget.split - budget).abs() < 1e-9);
          let (near, far) = if fork == "X" {
            (trial.budget.at_child, trial.budget.at_parent)
          } else {
            (trial.budget.at_parent, trial.budget.at_child)
          };
          assert!(near.is_none());
          assert_eq!(far.is_some(), endpoint.is_some());
          if let Some(expected) = endpoint {
            assert!((far.unwrap() - expected).abs() < 1e-9);
          }
          if distance == 1 && method == Method::Replace && !missing {
            assert_eq!(trial.kind, TrialKind::Replaced);
            assert_eq!(trial.factors, 2);
          }
          Ok(())
        })?;
        assert!(!first && pending.is_empty());
      }
    }
    Ok(())
  }

  #[rstest::rstest]
  #[case::retained("P")]
  #[case::suppressed("W")]
  #[case::shared_origin("T")]
  fn inserted_clade_joins_sequence_across_gap(#[case] start: &str) -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let s = "(G:0.08,H:0.12)S";
    let t = "(A:0.1,B:0.1)T";
    let p = format!("(W:0.1,{t}:0.1,C:0.1)P");
    let remaining = format!("({p}:0.1,D:0.1,E:0.1)R;");
    let original = match start {
      "W" => remaining.replace("W:0.1", &format!("(W:0.06,{s}:0.2)X:0.04")),
      "T" => remaining.replace(&format!("{t}:0.1"), &format!("({t}:0.06,{s}:0.2)X:0.04")),
      _ => remaining.replace(")P:", &format!(",{s}:0.2)P:")),
    };
    let data =
      ">W\nA--------TTT\n>A\nAAGGTACGTTTT\n>B\nAAGGTACGTTCT\n>C\nA--------TTT\n>D\nA--------TTT\n>E\nA--------TTT\n";
    let evidence = ">G\nAACGTACGTTTT\n>H\nAACGTTCGTTTA\n";
    let combined = format!("{data}{evidence}");
    let (original_lh, fit) = run_sparse_marginal_with_newick(&original, &combined, &model)?;
    let forest = run_sparse_marginal_with_newick(&remaining, data, &model)?.0
      + run_sparse_marginal_with_newick(&format!("{s};"), evidence, &model)?.0;
    let parsed = nwk_read(original.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
    let paths = PathStates::new(&fit.partition, schedule.schedule())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let key = |name| find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
    let (_, stem) = schedule.parent(key("S")).unwrap();
    let detached = &fit.edges.backward[&stem];
    let origin = if start == "T" {
      schedule.parent(key("X")).unwrap().1
    } else {
      stem
    };
    assert_eq!(fit.edges.backward[&origin].origins, [(1, 9)]);
    assert!(detached.msg_to_parent.variable.get(5).is_some());
    assert!(detached.msg_to_parent.variable.get(2).is_none());
    let rebuild = |target: &str, upper: f64, lower: f64| -> Result<f64, Report> {
      let joined = remaining.replace(
        &format!("{target}:0.1"),
        &format!("({target}:{lower},{s}:0.2)J:{upper}"),
      );
      Ok(run_sparse_marginal_with_newick(&joined, &combined, &model)?.0 - forest)
    };
    let mut expected = BTreeMap::new();
    for target in [t, "A", "B", "W", "C", "D", "E"] {
      if target == start || (start == "T" && target == t) {
        continue;
      }
      expected.insert(
        key(if target == t { "T" } else { target }),
        rebuild(target, 0.05, 0.05)?,
      );
    }
    // Joining above P can cause Fitch to move T's origin to P.
    // Hold P gapped for the walk: the inserted block of S remains
    // independent and cancels. Mask it on both sides of this rebuild.
    let masked = ">G\nA--------TTT\n>H\nA--------TTA\n";
    let masked_forest = run_sparse_marginal_with_newick(&remaining, data, &model)?.0
      + run_sparse_marginal_with_newick(&format!("{s};"), masked, &model)?.0;
    let separate = |target: &str, upper: f64, lower: f64| -> Result<f64, Report> {
      let joined = remaining.replace(
        &format!("{target}:0.1"),
        &format!("({target}:{lower},{s}:0.2)J:{upper}"),
      );
      Ok(run_sparse_marginal_with_newick(&joined, &format!("{data}{masked}"), &model)?.0 - masked_forest)
    };
    expected.insert(key("P"), separate(&p, 0.05, 0.05)?);
    let at_child = rebuild(t, 0.1, 0.)?;
    let at_parent = separate(t, 0., 0.1)?;
    assert!((rebuild(t, 0.05, 0.05)? - separate(t, 0.05, 0.05)?).abs() > 1e-3);
    for method in [Method::Fresh, Method::Replace] {
      let walk = Walk {
        plan: None,
        extension: None,
        member: None,
        fit: &fit,
        schedule: &schedule,
        paths: &paths,
        counts: fit.counts.as_ref().unwrap(),
        lengths: &lengths,
        cancel: &NoopCancel,
        verify: true,
        method,
        measure: false,
      };
      let mut pending = expected.clone();
      walk.visit(key("S"), 2, |trial| {
        let expected = if trial.kind == TrialKind::Stay {
          original_lh - forest
        } else {
          pending.remove(&trial.child).unwrap()
        };
        assert!(
          (trial.budget.split - expected).abs() < 1e-9,
          "{} got {} expected {expected}",
          &parsed.names[trial.child],
          trial.budget.split
        );
        if trial.child == key("T") {
          assert!((trial.budget.at_child.unwrap() - at_child).abs() < 1e-9);
          if start == "T" {
            assert!((trial.budget.at_parent.unwrap() - at_parent).abs() < 1e-9);
          }
        }
        Ok(())
      })?;
      assert!(pending.is_empty());
    }
    Ok(())
  }

  #[test]
  fn wide_root_reuses_the_changed_factor() -> Result<(), Report> {
    use std::fmt::Write;
    let mut tree = String::from("((A:0.2,S:0.3)X:0.2");
    let mut data = String::from(">A\nAAAA\n>S\nCAAA\n");
    for i in 0..32 {
      write!(tree, ",T{i}:0.8")?;
      writeln!(data, ">T{i}\n{}", ["ACGT", "CGTA", "GTAC", "TACG"][i % 4])?;
    }
    tree.push_str(")R;");
    let model = make_nonuniform_gtr()?;
    let (_, fit) = run_sparse_marginal_with_newick(&tree, &data, &model)?;
    let parsed = nwk_read(tree.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
    let paths = PathStates::new(&fit.partition, schedule.schedule())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let key = find_node_key_by_name(&parsed.graph, &parsed.names, "S").unwrap();
    let run = |fit: &SparseReconstruction, method| -> Result<Vec<Trial>, Report> {
      let walk = Walk {
        plan: None,
        extension: None,
        member: None,
        fit,
        schedule: &schedule,
        paths: &paths,
        counts: fit.counts.as_ref().unwrap(),
        lengths: &lengths,
        cancel: &NoopCancel,
        measure: false,
        verify: false,
        method,
      };
      let mut trials = Vec::new();
      let work = walk.visit(key, 1, |trial| {
        trials.push(trial);
        Ok(())
      })?;
      assert_eq!(work.frames, BTreeMap::from([(trials[1].kind, 1)]));
      assert_eq!(work.trials, BTreeMap::from([(trials[1].kind, 32)]));
      Ok(trials)
    };
    let fresh = run(&fit, Method::Fresh)?;
    let replace = run(&fit, Method::Replace)?;
    assert_eq!(fresh.len(), 33);
    // The root appears once on the merged edge. All 32 other edges
    // lead to tips, so only their interior splits need evaluation.
    assert!(fresh[0].budget.at_parent.is_some());
    assert!(fresh[0].budget.at_child.is_none());
    assert!(
      fresh[1..]
        .iter()
        .all(|trial| trial.budget.at_parent.is_none() && trial.budget.at_child.is_none())
    );
    assert_eq!(fresh.len(), replace.len());
    for (a, b) in fresh.iter().zip(&replace) {
      assert_eq!(a.child, b.child);
      assert!(
        (a.budget.split - b.budget.split).abs() < 1e-9,
        "{} vs {}",
        a.budget.split,
        b.budget.split
      );
    }
    assert_eq!(fresh.iter().map(|t| t.factors).sum::<usize>(), 32 * 32);
    assert_eq!(replace.iter().map(|t| t.factors).sum::<usize>(), 3 * 32);
    assert!(fresh[1..].iter().all(|t| t.kind == TrialKind::Fresh));
    assert!(replace[1..].iter().all(|t| t.kind == TrialKind::Replaced));

    // Rescaling a single old row preserves its likelihood ratios. The
    // reciprocal guard must route *every* sibling through fresh products.
    let mut tiny = fit.clone();
    let (fork, _) = schedule.parent(key).unwrap();
    let (_, upper) = schedule.parent(fork).unwrap();
    let old = &mut tiny.edges.backward.get_mut(upper).unwrap().msg_from_child;
    let (&pos, row) = old.variable.iter().next().expect("A and S differ");
    let scaled: SiteProfile = row.dis.iter().map(|v| v * 1e-30).collect();
    old.variable.insert(pos, row.state, &scaled);
    let fallback = run(&tiny, Method::Replace)?;
    assert_eq!(fallback.len(), fresh.len());
    assert_eq!(fallback[0].kind, TrialKind::Stay);
    for (actual, expected) in fallback[1..].iter().zip(&fresh[1..]) {
      assert_eq!(actual.kind, TrialKind::Fallback);
      assert_eq!(actual.child, expected.child);
      assert_eq!(actual.factors, expected.factors);
      assert!((actual.budget.split - expected.budget.split).abs() < 1e-12);
    }
    Ok(())
  }
}
