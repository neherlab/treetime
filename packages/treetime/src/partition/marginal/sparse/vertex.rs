use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, CandidateSites, SiteSlot};
use crate::partition::marginal::sparse::message::{
  GroupSpec, Operand, Operation, ProfileSpace, SiteRows, combine_messages, combine_messages_log_lh, group_specs,
  site_rows,
};
use crate::partition::marginal::sparse::partition::{FoldTolerance, PartitionMarginalSparse};
use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates, ReferenceSeq};
use crate::partition::marginal::sparse::primitive_profile::{detail_scope, scope};
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::{
  FitchSeqDistribution, SharedProfiles, SiteProfile, SparseNodeObs, SparseSeqDistribution,
};
use eyre::Report;
use itertools::Itertools;
use ndarray::Array1;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::interval::range_union::range_union;

/// A vertex at which messages are multiplied, with the ranges where its subtree has no data.
#[derive(Clone, Copy)]
pub(crate) struct Vertex<'a> {
  pub(crate) partition: &'a PartitionMarginalSparse,
  pub(crate) states: &'a PathStates<'a>,
  pub(crate) key: GraphNodeKey,
  pub(crate) obs: &'a SparseNodeObs,
  pub(crate) no_data: &'a [(usize, usize)],
  pub(crate) read_through: &'a [(usize, usize)],
}

#[derive(Clone, Debug, Default)]
pub(crate) struct ReadThrough {
  adjusted: Option<SparseNodeObs>,
  ranges: Vec<(usize, usize)>,
}

/// Computes the inherited composition and `(gained, inherited)` split over `target_ranges` (subsets of
/// `obs.ranges.non_char` where the node may inherit ancestral states through deletions).
pub(crate) fn inherited_composition(
  partition: &PartitionMarginalSparse,
  states: &PathStates<'_>,
  key: GraphNodeKey,
  obs: &SparseNodeObs,
  target_ranges: &[(usize, usize)],
) -> Result<(crate::seq::composition::Composition, Vec<(usize, usize)>, Vec<(usize, usize)>), Report> {
  if target_ranges.is_empty() {
    return Ok((obs.composition.clone(), Vec::new(), Vec::new()));
  }
  let node = states.node(key);
  let gained = node.ancestral_gaps(target_ranges);
  let inherited = range_difference(target_ranges, &gained);
  let mut composition = obs.composition.clone();
  if !inherited.is_empty() {
    let alphabet = &partition.alphabet;
    for (state, count) in alphabet
      .canonical()
      .zip(node.count_ancestral_states(alphabet, &inherited, &[])?)
    {
      composition.adjust_count(state, isize::try_from(count)?);
    }
  }
  Ok((composition, gained, inherited))
}

impl ReadThrough {
  pub(crate) fn new(
    partition: &PartitionMarginalSparse,
    states: &PathStates<'_>,
    key: GraphNodeKey,
    obs: &SparseNodeObs,
    no_data: &[(usize, usize)],
  ) -> Result<Self, Report> {
    scope("ReadThrough", obs.ranges.non_char.len(), || {
      let gapped = range_difference(&obs.ranges.non_char, no_data);
      let (composition, _gained, ranges) = inherited_composition(partition, states, key, obs, &gapped)?;
      if ranges.is_empty() {
        return Ok(Self::default());
      }
      let adjusted = SparseNodeObs {
        ranges: ObservationRanges::new(obs.ranges.unknown.clone(), range_difference(&obs.ranges.gaps, &ranges)),
        composition,
        fitch: FitchSeqDistribution::default(),
      };
      Ok(Self {
        adjusted: Some(adjusted),
        ranges,
      })
    })
  }

  pub(crate) fn obs<'o>(&'o self, own: &'o SparseNodeObs) -> &'o SparseNodeObs {
    self.adjusted.as_ref().unwrap_or(own)
  }

  pub(crate) fn ranges(&self) -> &[(usize, usize)] {
    &self.ranges
  }
}

/// A message arriving at a vertex as an operand of the product, and where its rows are indexed.
pub(crate) struct VertexFactor<'a> {
  pub(crate) operand: Operand<'a>,
  pub(crate) side: FactorSide<'a>,
}

impl<'a> VertexFactor<'a> {
  /// A message of probabilities that the product multiplies.
  pub(crate) const fn new(message: &'a SparseSeqDistribution, side: FactorSide<'a>) -> Self {
    Self {
      operand: Operand::multiply(message),
      side,
    }
  }

  /// The same message, holding log-probabilities.
  pub(crate) const fn in_log_space(mut self) -> Self {
    self.operand.space = ProfileSpace::LogProbability;
    self
  }

  /// The same message, divided out of the product.
  pub(crate) const fn divided(mut self) -> Self {
    self.operand.operation = Operation::Divide;
    self
  }

  const fn message(&self) -> &'a SparseSeqDistribution {
    self.operand.message
  }
}

#[derive(Clone, Copy)]
pub(crate) enum FactorSide<'a> {
  /// The message from a child, propagated to the vertex, with rows indexed by the states of the child.
  Child {
    child: GraphNodeKey,
    edge: GraphEdgeKey,
    no_data: &'a [(usize, usize)],
  },
  /// The message from the parent, propagated to the vertex, with rows indexed by the states of the parent.
  Parent { edge: GraphEdgeKey },
  /// A product of messages at the vertex, with rows indexed by the states of the vertex.
  Vertex,
  /// A message from a node that is not a neighbour of the vertex, propagated to the vertex, with rows indexed by the
  /// states of that node. The key lists, sorted by position, every position where the state of that node differs from
  /// the state of the vertex, as `(position, state of the vertex, state of the node)`. Only the placement prototype
  /// builds one, so far.
  Remote {
    key: &'a [(usize, AsciiChar, AsciiChar)],
    no_data: &'a [(usize, usize)],
    /// The gaps of that node, which tell a gap from an unknown where it has no data.
    gaps: &'a [(usize, usize)],
  },
}

/// The state of the node of a remote message at a position, given the state of the vertex there.
fn remote_state(key: &[(usize, AsciiChar, AsciiChar)], pos: usize, vertex_state: AsciiChar) -> AsciiChar {
  key
    .binary_search_by_key(&pos, |&(at, _, _)| at)
    .map_or(vertex_state, |found| key[found].2)
}

/// The state of the vertex at a position, given the state of the node of a remote message there.
fn vertex_state_of_remote(key: &[(usize, AsciiChar, AsciiChar)], pos: usize, remote: AsciiChar) -> AsciiChar {
  key
    .binary_search_by_key(&pos, |&(at, _, _)| at)
    .map_or(remote, |found| key[found].1)
}

/// Log-probability gap below the winning state at which `exp(gap)` underflows to literal IEEE-754 `0.0`.
pub(crate) const EXACT_UNDERFLOW_GAP: f64 = -750.0;

/// Default log-probability gap below the winning state for saturation clipping when `fold.absolute > 0.0`:
/// `exp(-50) ~= 1.93e-22`, so `1 + (K - 1) * exp(-50) == 1.0` bit-for-bit in `f64` even for 20-state alphabets
/// and off-diagonals stay 14 orders of magnitude below `FoldTolerance::default().absolute` (`1e-8`).
pub(crate) const DEFAULT_SATURATION_GAP: f64 = -50.0;

#[cfg(test)]
thread_local! {
  static SATURATION_GAP_OVERRIDE: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
  static PASS_SATURATION_DISABLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
pub(crate) fn with_saturation_config<T>(gap_override: Option<f64>, pass_enabled: bool, run: impl FnOnce() -> T) -> T {
  struct Restore(Option<f64>, bool);
  impl Drop for Restore {
    fn drop(&mut self) {
      SATURATION_GAP_OVERRIDE.with(|g| g.set(self.0));
      PASS_SATURATION_DISABLED.with(|d| d.set(self.1));
    }
  }
  let _restore = Restore(
    SATURATION_GAP_OVERRIDE.with(|g| g.replace(gap_override)),
    PASS_SATURATION_DISABLED.with(|d| d.replace(!pass_enabled)),
  );
  run()
}

/// Returns the active saturation log-gap for `fold`. Under `FoldTolerance::EXACT` (`absolute == 0.0`), always uses
/// `EXACT_UNDERFLOW_GAP` (-750) so exact log-odds are preserved.
pub(crate) fn saturation_gap(fold: FoldTolerance) -> f64 {
  if fold.absolute == 0.0 {
    return EXACT_UNDERFLOW_GAP;
  }
  #[cfg(test)]
  if let Some(gap) = SATURATION_GAP_OVERRIDE.with(std::cell::Cell::get) {
    return gap;
  }
  DEFAULT_SATURATION_GAP
}

pub(crate) fn pass_saturation_enabled() -> bool {
  #[cfg(test)]
  if PASS_SATURATION_DISABLED.with(std::cell::Cell::get) {
    return false;
  }
  true
}

/// Safety-bounded saturation policy governing both pre-product clipping (`vertex_product_saturated`)
/// and post-product saturated-row folding (`fold_saturated_at`).
///
/// `restorable_spread` is the maximum total log-odds spread that downstream divisions or carried
/// arms may later restore:
/// - `0.0` for a final probability-space product with no downstream division,
/// - `max_divisor_spread` for a log-space product with one downstream division,
/// - `2 * max1 + max2` for a cached polytomy hub supporting two arm removals plus one carried arm.
///
/// Any non-finite or negative `restorable_spread` disables both clipping and folding so recoverable
/// evidence is never destroyed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct SaturationGuard {
  gap: f64,
  restorable_spread: f64,
  clip_enabled: bool,
  fold_enabled: bool,
}

impl SaturationGuard {
  /// Guard for a final product with no subsequent division (`restorable_spread == 0.0`).
  pub(crate) fn for_final(fold: FoldTolerance, clip_enabled: bool) -> Self {
    Self {
      gap: saturation_gap(fold),
      restorable_spread: 0.0,
      clip_enabled,
      fold_enabled: false,
    }
  }

  /// Guard for a log-space product that may later have arms divided out or carried arms multiplied
  /// in, restoring at most `restorable_spread` nats of log-odds.
  pub(crate) fn for_divisible(
    fold: FoldTolerance,
    restorable_spread: f64,
    clip_enabled: bool,
    fold_enabled: bool,
  ) -> Self {
    Self {
      gap: saturation_gap(fold),
      restorable_spread,
      clip_enabled,
      fold_enabled,
    }
  }

  /// Common safety threshold `gap - restorable_spread` when `restorable_spread` is finite and
  /// non-negative; `None` if unbounded so neither clipping nor folding can destroy evidence.
  #[inline]
  pub(crate) fn safety_threshold(&self) -> Option<f64> {
    (self.restorable_spread.is_finite() && self.restorable_spread >= 0.0).then_some(self.gap - self.restorable_spread)
  }

  /// Threshold for pre-product saturation clipping (`vertex_product_saturated`), if enabled and safe.
  #[inline]
  pub(crate) fn clip_threshold(&self) -> Option<f64> {
    self.clip_enabled.then(|| self.safety_threshold()).flatten()
  }

  /// Threshold for post-product saturated-row folding (`fold_saturated_at`), if enabled and safe.
  #[inline]
  pub(crate) fn fold_threshold(&self) -> Option<f64> {
    self.fold_enabled.then(|| self.safety_threshold()).flatten()
  }

  /// Whether a cached product built under this guard may safely serve a reuse request whose
  /// combined removed and carried spread is `required_spread`.
  #[inline]
  pub(crate) fn allows_reuse(&self, required_spread: f64) -> bool {
    if self.clip_threshold().is_none() && self.fold_threshold().is_none() {
      return true;
    }
    required_spread.is_finite() && required_spread <= self.restorable_spread
  }
}

pub(crate) fn divisor_spread(message: &SparseSeqDistribution) -> f64 {
  let spread = |row: &[f64]| {
    let (min, max) = row.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), &v| {
      (min.min(v), max.max(v))
    });
    if min > 0.0 && max.is_finite() {
      max.ln() - min.ln()
    } else {
      f64::INFINITY
    }
  };
  message
    .shared
    .tables()
    .flat_map(SharedProfiles::iter)
    .map(|profile| spread(&profile.dis))
    .chain(message.variable.iter().map(|(_, site)| spread(site.dis)))
    .fold(0.0, f64::max)
}

pub(crate) fn saturated_winner_at(row: &[f64], threshold: f64) -> Option<usize> {
  let winner = row.iter().position(|&v| v == 0.0)?;
  row
    .iter()
    .enumerate()
    .all(|(index, &v)| index == winner || v < threshold)
    .then_some(winner)
}

/// Drops ranged tables and explicit rows in a log-space `full` product whose off-diagonal log-probabilities stay
/// below `threshold` (`saturation_gap - max_divisor_spread`) and match the winning state of the covering table.
/// Positions in `non_char` are never dropped because downstream divisions read them only from `variable`.
pub(crate) fn fold_saturated_at(
  full: &mut SparseSeqDistribution,
  threshold: f64,
  non_char: &[(usize, usize)],
  sequence: &dyn NodeSeq,
  alphabet: &Alphabet,
) -> usize {
  if !threshold.is_finite() {
    return 0;
  }
  let default_winner = |state: AsciiChar, shared: &SharedProfiles| {
    shared
      .get(state)
      .and_then(|profile| saturated_winner_at(&profile.dis, threshold))
  };
  if !full.shared.ranged.is_empty() {
    let default = &full.shared.default;
    let foldable = |profiles: &SharedProfiles| {
      profiles.iter().all(|profile| {
        saturated_winner_at(&profile.dis, threshold)
          .is_some_and(|winner| default_winner(profile.state, default) == Some(winner))
      })
    };
    let ranged = std::mem::take(&mut full.shared.ranged);
    full.shared.ranged = ranged.retained(|profiles| !foldable(profiles));
  }
  let positions: Vec<usize> = full.variable.iter().map(|(&pos, _)| pos).collect();
  if positions.is_empty() {
    return 0;
  }
  let mut references = Vec::with_capacity(positions.len());
  sequence.for_each_point_state(&positions, &mut |pos, state| references.push((pos, state)));
  let shared = &full.shared;
  let before = full.variable.len();
  full.variable.retain(|pos, label, dis| {
    let readable = !range_contains(non_char, pos)
      && references
        .binary_search_by_key(&pos, |&(at, _)| at)
        .is_ok_and(|index| references[index].1 == label && alphabet.is_canonical(label));
    let foldable = readable
      && saturated_winner_at(dis, threshold)
        .is_some_and(|winner| default_winner(label, shared.at(pos)) == Some(winner));
    !foldable
  });
  before - full.variable.len()
}

/// The product of the messages arriving at a vertex, on the sites where its subtree has data,
/// optionally clipping ranged groups whose off-diagonal log-probability stays strictly below
/// `saturated_below`.
///
/// The backward pass multiplies the messages of all children, the forward pass those of the parent
/// and all children but one, or divides one child out of the product of all. With a weight, the
/// product includes the prior. The output space says whether the product holds probabilities or
/// log-probabilities.
pub(crate) fn vertex_product_saturated(
  vertex: &Vertex<'_>,
  factors: &[VertexFactor<'_>],
  gtr_weight: Option<&Array1<f64>>,
  output: ProfileSpace,
  saturated_below: Option<f64>,
) -> Result<SparseSeqDistribution, Report> {
  let sequence = ReferenceSeq(vertex.states.node(vertex.key));
  vertex_product_inner(
    vertex,
    &sequence,
    SiteLabels::FromFactors,
    factors,
    gtr_weight,
    output,
    saturated_below,
  )
}

/// The same product, with the states of the vertex read by something other than the node itself, which also labels
/// the candidate sites. A placement reads the states a node inherits where it has none of its own.
pub(crate) fn vertex_product_with_sequence(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  factors: &[VertexFactor<'_>],
  gtr_weight: Option<&Array1<f64>>,
  output: ProfileSpace,
  saturated_below: Option<f64>,
) -> Result<SparseSeqDistribution, Report> {
  vertex_product_inner(
    vertex,
    sequence,
    SiteLabels::FromSequence,
    factors,
    gtr_weight,
    output,
    saturated_below,
  )
}

/// The same product, returning only its scalar log-likelihood without constructing output tables or explicit rows.
pub(crate) fn vertex_log_lh_with_sequence(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  factors: &[VertexFactor<'_>],
  gtr_weight: Option<&Array1<f64>>,
) -> Result<LogLh, Report> {
  let sites = candidate_sites(vertex, sequence, SiteLabels::FromSequence, factors);
  let operands = factors.iter().map(|factor| factor.operand).collect_vec();
  with_group_specs(vertex, factors, &[], |specs| {
    combine_messages_log_lh(
      &vertex.obs.composition,
      &operands,
      &sites,
      &vertex.partition.alphabet,
      gtr_weight,
      sequence,
      specs,
    )
  })
}

/// Where the states of the vertex at the candidate sites come from.
#[derive(Clone, Copy, PartialEq, Eq)]
enum SiteLabels {
  /// From the factors: the substitutions of the edges and the states of the rows, as the passes read them.
  FromFactors,
  /// From the sequence of the vertex, as a placement reads it.
  FromSequence,
}

fn vertex_product_inner(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  labels: SiteLabels,
  factors: &[VertexFactor<'_>],
  gtr_weight: Option<&Array1<f64>>,
  output: ProfileSpace,
  saturated_below: Option<f64>,
) -> Result<SparseSeqDistribution, Report> {
  let sites = candidate_sites(vertex, sequence, labels, factors);
  let operands = factors.iter().map(|factor| factor.operand).collect_vec();
  let Saturated { ranges, log_lh } = saturated_below
    .map(|bound| saturated_ranges(vertex, sequence, factors, gtr_weight, &sites, bound))
    .transpose()?
    .flatten()
    .unwrap_or_default();
  let mut product = with_group_specs(vertex, factors, &ranges, |specs| {
    combine_messages(
      &vertex.obs.composition,
      &operands,
      &sites,
      &vertex.partition.alphabet,
      gtr_weight,
      sequence,
      specs,
      vertex.partition.fold,
      output,
    )
  })?;
  product.log_lh += log_lh;
  Ok(product)
}

#[cfg(test)]
thread_local! {
  static SATURATED_SITES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
pub(crate) fn take_saturated_sites() -> usize {
  SATURATED_SITES.with(|count| count.replace(0))
}

#[derive(Default)]
struct Saturated {
  ranges: Vec<(usize, usize)>,
  log_lh: LogLh,
}

fn largest_off_diagonal(rows: &[SiteProfile]) -> f64 {
  rows
    .iter()
    .enumerate()
    .flat_map(|(index, row)| {
      row
        .iter()
        .enumerate()
        .filter(move |&(other, _)| other != index)
        .map(move |(_, &v)| v - row[index])
    })
    .fold(f64::NEG_INFINITY, f64::max)
}

fn saturated_ranges(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  factors: &[VertexFactor<'_>],
  gtr_weight: Option<&Array1<f64>>,
  sites: &CandidateSites,
  bound: f64,
) -> Result<Option<Saturated>, Report> {
  if factors.len() < 2 {
    return Ok(None);
  }
  scope("Saturated", factors.len(), || {
    let Vertex {
      partition,
      obs,
      no_data,
      ..
    } = *vertex;
    let alphabet = &partition.alphabet;
    let canonical = alphabet.canonical().collect_vec();
    let log_rows = |factor: &VertexFactor<'_>, profiles: &SharedProfiles| {
      canonical
        .iter()
        .map(|&state| {
          profiles
            .get(state)
            .map(|profile| factor.operand.log_row(ProfileSpace::LogProbability, &profile.dis))
        })
        .collect::<Option<Vec<_>>>()
    };
    let mut level = if let Some(pi) = gtr_weight {
      let (min_p, max_p) = pi
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)));
      if min_p <= 0.0 || !max_p.is_finite() {
        return Ok(None);
      }
      max_p.ln() - min_p.ln()
    } else {
      0.0
    };
    let mut defaults = Vec::with_capacity(factors.len());
    for factor in factors {
      if factor.operand.operation == Operation::Divide {
        return Ok(None);
      }
      let Some(rows) = log_rows(factor, &factor.message().shared.default) else {
        return Ok(None);
      };
      let largest = largest_off_diagonal(&rows);
      level += largest;
      defaults.push((rows, largest));
    }
    if level >= bound {
      return Ok(None);
    }
    let mut events: Vec<(usize, f64)> = vec![];
    let mut pieces: Vec<(usize, Option<Vec<SiteProfile>>, Vec<(usize, usize)>)> = vec![];
    for (index, factor) in factors.iter().enumerate() {
      let largest = defaults[index].1;
      let ranged = &factor.message().shared.ranged;
      let mut table_rows = Vec::with_capacity(ranged.len());
      let mut table_deficits = Vec::with_capacity(ranged.len());
      let mut table_ranges: Vec<Vec<(usize, usize)>> = vec![Vec::new(); ranged.len()];
      for profiles in ranged.profiles() {
        let Some(rows) = log_rows(factor, profiles) else {
          return Ok(None);
        };
        table_deficits.push(largest_off_diagonal(&rows) - largest);
        table_rows.push(rows);
      }
      for &(start, end, id) in ranged.spans() {
        let deficit = table_deficits[id];
        events.push((start, deficit));
        events.push((end, -deficit));
        table_ranges[id].push((start, end));
      }
      for (rows, ranges) in table_rows.into_iter().zip(table_ranges) {
        if !ranges.is_empty() {
          pieces.push((index, Some(rows), ranges));
        }
      }
      let missing = match factor.side {
        FactorSide::Child { no_data, .. } | FactorSide::Remote { no_data, .. } => {
          range_difference(no_data, &obs.ranges.non_char)
        },
        FactorSide::Parent { .. } | FactorSide::Vertex => vec![],
      };
      for &(start, end) in &missing {
        events.push((start, -largest));
        events.push((end, largest));
      }
      if !missing.is_empty() {
        pieces.push((index, None, missing));
      }
    }
    if pieces.is_empty() {
      return Ok(None);
    }
    events.sort_by_key(|&(pos, _)| pos);
    let mut saturated: Vec<(usize, usize)> = vec![];
    let mut from = 0;
    let mut next_event = 0;
    loop {
      let to = events.get(next_event).map_or(partition.length, |&(pos, _)| pos);
      if to > from && level < bound {
        match saturated.last_mut() {
          Some(last) if last.1 == from => last.1 = to,
          _ => saturated.push((from, to)),
        }
      }
      if next_event == events.len() {
        break;
      }
      while let Some(&(pos, change)) = events.get(next_event)
        && pos == to
      {
        level += change;
        next_event += 1;
      }
      from = to;
    }
    let exclude = range_union(&[obs.ranges.non_char.clone(), no_data.to_vec()]);
    let saturated = range_difference(&saturated, &exclude);
    if saturated.is_empty() {
      return Ok(None);
    }
    #[cfg(test)]
    SATURATED_SITES
      .with(|count| count.set(count.get() + saturated.iter().map(|(start, end)| end - start).sum::<usize>()));
    let listed = sites.iter().map(|(pos, _, _)| pos).collect_vec();
    let mut log_lh = 0.0;
    for (index, rows, ranges) in pieces {
      let clipped = range_intersection(&[ranges, saturated.clone()]);
      if clipped.is_empty() {
        continue;
      }
      let defaults = &defaults[index].0;
      let counts = scope("Counts", clipped.len(), || {
        sequence.count_states(alphabet, &clipped, &listed)
      })?;
      for (state, &count) in counts.iter().enumerate() {
        if count > 0 {
          let own = rows.as_ref().map_or(0.0, |rows| rows[state][state]);
          log_lh += count.to_f64_exact() * (own - defaults[state][state]);
        }
      }
    }
    Ok(Some(Saturated {
      ranges: saturated,
      log_lh: LogLh::new(log_lh),
    }))
  })
}

/// The rows of the product of the factors at the vertex before they are multiplied, with the states of the vertex read
/// by `sequence`, as a placement reads them. Each factor gives its message as it is, unpropagated.
pub(crate) fn vertex_site_rows(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  factors: &[VertexFactor<'_>],
) -> Result<SiteRows, Report> {
  let sites = candidate_sites(vertex, sequence, SiteLabels::FromSequence, factors);
  let messages = factors.iter().map(VertexFactor::message).collect_vec();
  with_group_specs(vertex, factors, &[], |specs| {
    site_rows(
      &vertex.obs.composition,
      &messages,
      &sites,
      &vertex.partition.alphabet,
      sequence,
      specs,
    )
  })
}

/// The explicit sites of a product at the vertex: every position where a factor has a row of its own, a change of an
/// edge or a key, or the vertex is gapped, with the state of the vertex and the state each factor reads its rows by.
fn candidate_sites(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  labels: SiteLabels,
  factors: &[VertexFactor<'_>],
) -> CandidateSites {
  scope("Candidates", factors.len(), || {
    let Vertex {
      partition,
      states,
      key,
      obs,
      no_data,
      read_through,
    } = *vertex;
    let alphabet = &partition.alphabet;
    let n_events: usize = factors
      .iter()
      .map(|factor| {
        let subs = match factor.side {
          FactorSide::Child { edge, .. } | FactorSide::Parent { edge } => partition.obs_edges()[&edge].fitch_subs().len(),
          FactorSide::Vertex => 0,
          FactorSide::Remote { key, .. } => key.len(),
        };
        2 * subs + factor.message().variable.len()
      })
      .sum();

    let gapped = range_difference(&obs.ranges.non_char, no_data);
    let n_events = n_events + gapped.iter().map(|(start, end)| end - start).sum::<usize>();
    let mut events = CandidateSiteEvents::with_capacity(factors.len(), n_events);
    for pos in gapped.iter().flat_map(|&(start, end)| start..end) {
      events.or_insert(pos, SiteSlot::State, alphabet.gap());
    }
    for (index, factor) in factors.iter().enumerate() {
      match factor.side {
        FactorSide::Child { edge, .. } => {
          for mutation in partition.obs_edges()[&edge].fitch_subs() {
            events.insert(mutation.pos(), SiteSlot::State, mutation.reff());
            events.insert(mutation.pos(), SiteSlot::Reference(index), mutation.qry());
          }
          for (pos, profile) in &factor.message().variable {
            events.or_insert(
              *pos,
              SiteSlot::State,
              states.likelihood_parent_state(edge, *pos, profile.state),
            );
          }
        },
        FactorSide::Parent { edge } => {
          for mutation in partition.obs_edges()[&edge].fitch_subs() {
            events.or_insert(mutation.pos(), SiteSlot::State, mutation.qry());
            events.insert(mutation.pos(), SiteSlot::Reference(index), mutation.reff());
          }
          for (pos, profile) in &factor.message().variable {
            if range_contains(no_data, *pos) {
              continue;
            }
            // Where the vertex has a state but the edge deletes it, which only a placement meets, the vertex keeps the
            // state of the parent, read through the deletion.
            let state = if range_contains(&obs.ranges.non_char, *pos) {
              profile.state
            } else {
              let child_state = states.likelihood_child_state(edge, *pos, profile.state);
              if alphabet.is_canonical(child_state) {
                child_state
              } else {
                profile.state
              }
            };
            events.or_insert(*pos, SiteSlot::State, state);
            events.or_insert(*pos, SiteSlot::Reference(index), profile.state);
          }
        },
        FactorSide::Vertex => {
          for (pos, profile) in &factor.message().variable {
            if !range_contains(no_data, *pos) {
              events.or_insert(*pos, SiteSlot::State, profile.state);
            }
          }
        },
        FactorSide::Remote {
          key,
          no_data: remote_no_data,
          ..
        } => {
          for &(pos, vertex_state, remote) in key {
            if !range_contains(remote_no_data, pos) && !range_contains(no_data, pos) {
              events.or_insert(pos, SiteSlot::State, vertex_state);
              events.insert(pos, SiteSlot::Reference(index), remote);
            }
          }
          for (pos, profile) in &factor.message().variable {
            if range_contains(remote_no_data, *pos) || range_contains(no_data, *pos) {
              continue;
            }
            // Where the vertex has no state of its own, the row stands for the state of the remote node.
            let state = if range_contains(&obs.ranges.non_char, *pos) {
              profile.state
            } else {
              vertex_state_of_remote(key, *pos, profile.state)
            };
            events.or_insert(*pos, SiteSlot::State, state);
            events.or_insert(*pos, SiteSlot::Reference(index), profile.state);
          }
        },
      }
    }
    {
      // Read through deletions, an insertion where the upper end has a state is a substitution, which the edges list as
      // explicit sites.
      for (index, factor) in factors.iter().enumerate() {
        let (child, upper_is_vertex) = match factor.side {
          FactorSide::Child { child, .. } => (child, true),
          FactorSide::Parent { .. } => (key, false),
          FactorSide::Vertex | FactorSide::Remote { .. } => continue,
        };
        for &(pos, upper, lower) in states.insertion_changes(child) {
          if !alphabet.is_canonical(upper) || range_contains(no_data, pos) {
            continue;
          }
          let (vertex_state, reference) = if upper_is_vertex {
            (upper, lower)
          } else {
            (lower, upper)
          };
          events.insert(pos, SiteSlot::State, vertex_state);
          events.insert(pos, SiteSlot::Reference(index), reference);
        }
      }
    }
    let mut sites = events.finish();
    sites.relabel(|pos, state| own_state(alphabet, obs, pos, state));
    let points: Vec<usize> = match labels {
      SiteLabels::FromSequence => sites
        .iter()
        .filter(|&(pos, _, _)| !range_contains(&obs.ranges.non_char, pos))
        .map(|(pos, _, _)| pos)
        .collect(),
      SiteLabels::FromFactors => sites
        .iter()
        .filter(|&(pos, _, _)| range_contains(read_through, pos))
        .map(|(pos, _, _)| pos)
        .collect(),
    };
    // Every candidate site where the vertex has a state takes it from the sequence, in one descent of the composition
    // index. The states that the factors give are those of rows, which at a node gapped in the passes is only the most
    // likely state, and an indel gives none where a placement reads the vertex through a deletion.
    if !points.is_empty() {
      detail_scope("Labels", points.len(), || {
        sites.relabel_sorted_points(&points, |pts, visit| sequence.for_each_point_state(pts, visit));
      });
    }
    sites.fill_missing_references(|index, pos, state| match factors[index].side {
      FactorSide::Child { child, edge, no_data } => {
        if range_contains(no_data, pos) {
          if range_contains(&partition.obs_nodes()[&child].ranges.gaps, pos) {
            alphabet.gap()
          } else {
            alphabet.unknown()
          }
        } else {
          let child_state = states.likelihood_child_state(edge, pos, state);
          if alphabet.is_canonical(child_state) {
            child_state
          } else {
            state
          }
        }
      },
      FactorSide::Parent { edge } => states.likelihood_parent_state(edge, pos, state),
      FactorSide::Vertex => state,
      FactorSide::Remote { key, no_data, gaps } => {
        if range_contains(no_data, pos) {
          if range_contains(gaps, pos) {
            alphabet.gap()
          } else {
            alphabet.unknown()
          }
        } else {
          let remote = remote_state(key, pos, state);
          if alphabet.is_canonical(remote) { remote } else { state }
        }
      },
    });
    sites
  })
}

/// The groups of ranges on which every factor has the same row, handed to `visit`.
fn with_group_specs<R>(
  vertex: &Vertex<'_>,
  factors: &[VertexFactor<'_>],
  saturated: &[(usize, usize)],
  visit: impl FnOnce(&mut dyn Iterator<Item = GroupSpec>) -> R,
) -> R {
  let Vertex { obs, no_data, .. } = *vertex;
  let layers = factors
    .iter()
    .map(|factor| &factor.message().shared.ranged)
    .collect_vec();
  let missing: Vec<&[(usize, usize)]> = factors
    .iter()
    .map(|factor| match factor.side {
      FactorSide::Child { no_data, .. } | FactorSide::Remote { no_data, .. } => no_data,
      FactorSide::Parent { .. } | FactorSide::Vertex => &[][..],
    })
    .collect();
  let exclude = range_union(&[obs.ranges.non_char.clone(), no_data.to_vec(), saturated.to_vec()]);
  let mut specs = group_specs(&layers, &missing, &exclude);
  visit(&mut specs)
}
