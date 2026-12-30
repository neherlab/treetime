use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::sparse::candidate_sites::CandidateSites;
use crate::partition::marginal::sparse::partition::FoldTolerance;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::storage::sparse::{
  INLINE_STATES, MissingRows, RangedTables, SharedProfiles, SharedTable, SharedTables, SiteProfile,
  SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use crate::{make_error, make_internal_report};
use eyre::Report;
use indexmap::IndexMap;
use itertools::{Itertools, izip};
use ndarray::linalg::general_mat_vec_mul;
use ndarray::{Array1, Array2, ArrayView2, ArrayViewMut1, aview_mut1, aview1};
use smallvec::{SmallVec, smallvec};
use std::collections::BTreeMap;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::array::softmax_with_log_norm::softmax_with_log_norm_inplace;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;

/// What the rows of a message or of a product hold. A product kept in log space keeps every state, however unlikely,
/// so that a message can later be divided out of it exactly.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum ProfileSpace {
  #[default]
  Probability,
  LogProbability,
}

impl ProfileSpace {
  /// Normalizes log values in place, to rows of this space, and returns the log of the norm.
  fn normalize(self, dis: &mut SiteProfile) -> f64 {
    match self {
      Self::Probability => softmax_with_log_norm_inplace(aview_mut1(dis)),
      Self::LogProbability => log_normalize_inplace(dis),
    }
  }

  fn is_close(self, fold: FoldTolerance, candidate: &[f64], shared: &[f64]) -> bool {
    match self {
      Self::Probability => fold.is_close(candidate, shared),
      Self::LogProbability => fold.is_close_log(candidate, shared),
    }
  }
}

/// Whether a product multiplies a message or divides it out.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Operation {
  #[default]
  Multiply,
  Divide,
}

/// A message of a product: what its rows hold, and whether the product multiplies it or divides it out.
#[derive(Clone, Copy)]
pub(crate) struct Operand<'a> {
  pub(crate) message: &'a SparseSeqDistribution,
  pub(crate) space: ProfileSpace,
  pub(crate) operation: Operation,
}

impl<'a> Operand<'a> {
  /// A message of probabilities that the product multiplies.
  pub(crate) const fn multiply(message: &'a SparseSeqDistribution) -> Self {
    Self {
      message,
      space: ProfileSpace::Probability,
      operation: Operation::Multiply,
    }
  }

  fn log_lh(&self) -> LogLh {
    match self.operation {
      Operation::Multiply => self.message.log_lh,
      Operation::Divide => LogLh::new(-self.message.log_lh.value()),
    }
  }

  /// The logs of a row of the message, negated if the message is divided out.
  pub(crate) fn log_row(&self, output: ProfileSpace, row: &[f64]) -> SiteProfile {
    let mut log_row: SiteProfile = smallvec![0.0; row.len()];
    self.add_row(output, &mut log_row, row);
    log_row
  }

  /// Adds the logs of a row of the message to a product, or subtracts them if the message is divided out.
  ///
  /// A product kept in log space, or one that divides, takes the log of a zero probability as `LOG_ZERO` instead of
  /// minus infinity, so that dividing the same zero out again cancels it exactly and recovers the product of the other
  /// messages. The state with the zero vanishes only as long as the other messages do not favour it over the remaining
  /// states by more than `-LOG_ZERO` at that site; see `LOG_ZERO`.
  fn add_row(&self, output: ProfileSpace, log_vec: &mut [f64], row: &[f64]) {
    let log: fn(f64) -> f64 = match (self.space, output, self.operation) {
      (ProfileSpace::LogProbability, _, _) => |v| v,
      (ProfileSpace::Probability, ProfileSpace::LogProbability, _)
      | (ProfileSpace::Probability, _, Operation::Divide) => |p| if p > 0.0 { p.ln() } else { LOG_ZERO },
      (ProfileSpace::Probability, ProfileSpace::Probability, Operation::Multiply) => f64::ln,
    };
    match self.operation {
      Operation::Multiply => izip!(log_vec, row).for_each(|(lv, &v)| *lv += log(v)),
      Operation::Divide => izip!(log_vec, row).for_each(|(lv, &v)| *lv -= log(v)),
    }
  }
}

/// The log of a zero probability in products that divide: far below the log of the smallest positive double, about
/// -745, yet finite, so that dividing the zero out again cancels it.
///
/// This is an approximation. A state with a zero factor keeps a weight of `exp(LOG_ZERO)` relative to the other
/// factors, so it does not vanish if those favour it by more than `-LOG_ZERO` over every other state at the site. A
/// propagated message moves the log of a state by a few nats, so this takes thousands of children pulling the same way
/// at the site of an exact zero, which only arises with a zero substitution rate, zero exchangeabilities, or a clamped
/// transition matrix. Exact handling would count the zero factors of every state alongside the finite log product.
const LOG_ZERO: f64 = -1e4;

#[expect(clippy::too_many_arguments, reason = "the inputs of one message product")]
pub(crate) fn combine_messages(
  composition: &Composition,
  operands: &[Operand<'_>],
  sites: &CandidateSites,
  alphabet: &Alphabet,
  gtr_weight: Option<&Array1<f64>>,
  sequence: &dyn NodeSeq,
  specs: impl IntoIterator<Item = GroupSpec>,
  fold: FoldTolerance,
  output: ProfileSpace,
) -> Result<SparseSeqDistribution, Report> {
  if let Some(operand) = operands
    .iter()
    .find(|operand| operand.operation == Operation::Divide && !operand.message.log_lh.value().is_finite())
  {
    return make_error!(
      "Cannot divide a message with log-likelihood {} out of a product: the data have zero likelihood under the model",
      operand.message.log_lh.value()
    );
  }
  let n_states = alphabet.n_canonical();
  let mut seq_dis = SparseSeqDistribution {
    shared: SharedTables::default(),
    variable: VarPosMap::with_capacity(sites.len()),
    log_lh: operands.iter().map(Operand::log_lh).sum(),
  };

  let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
  let mut kept_counts = canonical
    .iter()
    .map(|&state| {
      composition
        .get(state)
        .ok_or_else(|| make_internal_report!("Canonical state {state} has no count"))
    })
    .collect::<Result<SmallVec<[usize; INLINE_STATES]>, Report>>()?;
  let mut weights: SmallVec<[f64; INLINE_STATES]> = kept_counts.iter().map(|count| count.to_f64_exact()).collect();

  let initial_log: SiteProfile =
    gtr_weight.map_or_else(|| smallvec![0.0; n_states], |w| w.iter().map(|p| p.ln()).collect());
  let log_tables: SmallVec<[SharedTables; 2]> = operands
    .iter()
    .map(|operand| {
      operand
        .message
        .shared
        .map_dis(|profile| operand.log_row(output, profile))
    })
    .collect();
  let shared: SmallVec<[DefaultProduct; INLINE_STATES]> = canonical
    .iter()
    .map(|&state| {
      let mut dis = initial_log.clone();
      for log_tables in &log_tables {
        add_log(&mut dis, log_tables.default[state].dis.iter().copied());
      }
      let log_product = dis.clone();
      let log_norm = output.normalize(&mut dis);
      DefaultProduct {
        log_product,
        dis,
        log_norm,
      }
    })
    .collect();
  let mut ranged = Vec::new();
  let mut missing: Option<MissingTable> = None;
  for (spec, counts) in counted_groups(specs, sites, sequence, alphabet) {
    #[cfg(test)]
    record_walk(|phase, census| {
      let with_data = spec
        .factors_of(operands.len())
        .filter(|factor| !matches!(factor, Factor::Missing))
        .count();
      let entry = census.entry((phase, with_data, operands.len())).or_default();
      entry.specs += 1;
      entry.sites += spec.ranges.iter().map(|&(start, end)| end - start).sum::<usize>();
    });
    let profiles = canonical
      .iter()
      .zip(&shared)
      .map(|(&state, base)| {
        let mut dis = if spec.factors.len() * 2 < operands.len() && base.log_product.iter().all(|x| x.is_finite()) {
          let mut dis = base.log_product.clone();
          for &(message, factor) in &spec.factors {
            for (v, d) in dis.iter_mut().zip(&log_tables[message].default[state].dis) {
              *v -= d;
            }
            if let Factor::Group(group) = factor {
              add_log(
                &mut dis,
                log_tables[message].ranged.tables()[group].profiles[state]
                  .dis
                  .iter()
                  .copied(),
              );
            }
          }
          dis
        } else {
          let mut dis = initial_log.clone();
          for (message, factor) in spec.factors_of(operands.len()).enumerate() {
            match factor {
              Factor::Missing => {},
              Factor::Default => add_log(&mut dis, log_tables[message].default[state].dis.iter().copied()),
              Factor::Group(group) => {
                add_log(
                  &mut dis,
                  log_tables[message].ranged.tables()[group].profiles[state]
                    .dis
                    .iter()
                    .copied(),
                );
              },
            }
          }
          dis
        };
        let log_norm = output.normalize(&mut dis);
        (dis, log_norm)
      })
      .collect_vec();
    let keep = spec.keep
      || izip!(&profiles, &shared, &counts)
        .any(|((dis, _), shared, &count)| count > 0 && !output.is_close(fold, dis, &shared.dis));
    let joins_missing = spec.keep
      && output == ProfileSpace::Probability
      && merge_missing_tables()
      && izip!(&profiles, &shared).all(|((dis, _), shared)| same_bits(dis, &shared.dis));
    let mut profiles_kept = SharedProfiles::default();
    for (index, (&state, (dis, log_norm))) in izip!(&canonical, profiles).enumerate() {
      let count = counts[index];
      if count > 0 {
        seq_dis.log_lh += LogLh::new(count.to_f64_exact() * log_norm);
      }
      weights[index] -= count.to_f64_exact();
      if keep {
        kept_counts[index] = kept_counts[index]
          .checked_sub(count)
          .ok_or_else(|| make_internal_report!("Ranged tables exceed composition for {state}"))?;
        if !joins_missing {
          profiles_kept.insert(state, count, dis);
        }
      }
    }
    if joins_missing {
      let table = missing.get_or_insert_with(|| {
        ranged.push(SharedTable::default());
        MissingTable {
          index: ranged.len() - 1,
          counts: smallvec![0; n_states],
          ranges: vec![],
        }
      });
      for (total, count) in izip!(&mut table.counts, &counts) {
        *total += count;
      }
      table.ranges.extend(spec.ranges);
    } else if keep {
      ranged.push(SharedTable {
        ranges: spec.ranges.into(),
        profiles: profiles_kept,
      });
    }
  }
  if let Some(MissingTable {
    index,
    counts,
    mut ranges,
  }) = missing
  {
    ranges.sort_unstable();
    let mut joined: Vec<(usize, usize)> = Vec::with_capacity(ranges.len());
    for (start, end) in ranges {
      match joined.last_mut() {
        Some(last) if last.1 == start => last.1 = end,
        _ => joined.push((start, end)),
      }
    }
    let mut profiles = SharedProfiles::default();
    for (&state, base, &count) in izip!(&canonical, &shared, &counts) {
      profiles.insert(state, count, base.dis.clone());
    }
    ranged[index] = SharedTable {
      ranges: joined.into(),
      profiles,
    };
  }
  seq_dis.shared = SharedTables::new(SharedProfiles::default(), ranged);
  #[cfg(test)]
  record_walk(|phase, census| {
    let entry = census.entry((phase, usize::MAX, 1)).or_default();
    entry.calls += 1;
    entry.explicit += sites.iter().count();
    entry.tables += seq_dis.shared.ranged.tables().len();
  });

  for (pos, state, references) in sites.iter() {
    let mut log_vec = initial_log.clone();

    for (index, (operand, reference)) in izip!(operands, references).enumerate() {
      let log_shared = log_tables[index].at(pos);
      if let Some(var) = operand.message.variable.get(pos) {
        operand.add_row(output, &mut log_vec, var.dis);
      } else if let Some(ref_state) = *reference {
        if alphabet.is_canonical(ref_state) {
          add_log(&mut log_vec, log_shared[ref_state].dis.iter().copied());
        }
      } else {
        add_log(&mut log_vec, log_shared[state].dis.iter().copied());
      }
    }

    let log_norm = output.normalize(&mut log_vec);
    let dis = log_vec;
    seq_dis.log_lh += LogLh::new(log_norm);
    let index = canonical.iter().position(|&c| c == state);
    if let Some(index) = index {
      weights[index] -= 1.0;
    }

    let label = if let Some(index) = index {
      let group = seq_dis.shared.ranged.index_at(pos);
      if group.is_none() && output.is_close(fold, &dis, &shared[index].dis) {
        continue;
      }
      kept_counts[index] = kept_counts[index]
        .checked_sub(1)
        .ok_or_else(|| make_internal_report!("Candidates exceed composition for {state} at {pos}"))?;
      if let Some(group) = group
        && let Some(profile) = seq_dis.shared.ranged.profile_mut(group, state)
        && output.is_close(fold, &dis, &profile.dis)
      {
        profile.count += 1;
        continue;
      }
      state
    } else {
      alphabet.char(most_likely_state(&aview1(&dis)).unwrap_or(0))
    };
    seq_dis.variable.insert(pos, label, &dis);
  }

  for (index, (&state, DefaultProduct { dis, log_norm, .. })) in izip!(&canonical, shared).enumerate() {
    if weights[index] < 0.0 {
      return Err(make_internal_report!("Shared sites exceed composition for {state}"));
    }
    if weights[index] > 0.0 {
      seq_dis.log_lh += LogLh::new(weights[index] * log_norm);
    }
    seq_dis.shared.default.insert(state, kept_counts[index], dis);
  }
  // One slot was reserved per candidate; folded candidates leave theirs unused.
  seq_dis.variable.compact();
  #[cfg(test)]
  record_walk(|phase, _| {
    let node = WALK_NODE.with(std::cell::Cell::get);
    WALK_NODES.with(|nodes| {
      let mut nodes = nodes.borrow_mut();
      let entry = nodes.entry((phase, node)).or_default();
      entry[0] += 1;
      entry[1] += sites.iter().count();
      entry[2] += seq_dis.variable.len();
    });
  });
  Ok(seq_dis)
}

struct MissingTable {
  index: usize,
  counts: SmallVec<[usize; INLINE_STATES]>,
  ranges: Vec<(usize, usize)>,
}

fn same_bits(a: &[f64], b: &[f64]) -> bool {
  a.len() == b.len() && izip!(a, b).all(|(x, y)| x.to_bits() == y.to_bits())
}

#[cfg(test)]
thread_local! {
  static NO_MISSING_MERGE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct WalkCount {
  pub(crate) calls: usize,
  pub(crate) specs: usize,
  pub(crate) sites: usize,
  pub(crate) explicit: usize,
  pub(crate) tables: usize,
  pub(crate) nanos: u128,
}

#[cfg(test)]
pub(crate) type WalkCensus = BTreeMap<(&'static str, usize, usize), WalkCount>;

#[cfg(test)]
thread_local! {
  static WALK_PHASE: std::cell::Cell<Option<&'static str>> = const { std::cell::Cell::new(None) };
  pub(crate) static WALK_CENSUS: std::cell::RefCell<Option<WalkCensus>> = const { std::cell::RefCell::new(None) };
  static WALK_NODE: std::cell::Cell<usize> = const { std::cell::Cell::new(usize::MAX) };
  pub(crate) static WALK_NODES: std::cell::RefCell<BTreeMap<(&'static str, usize), [usize; 3]>> = const { std::cell::RefCell::new(BTreeMap::new()) };
}

#[cfg(test)]
struct WalkTimer {
  phase: &'static str,
  previous: Option<&'static str>,
  previous_node: usize,
  start: std::time::Instant,
}

#[cfg(test)]
impl WalkTimer {
  fn start(phase: &'static str, node: usize) -> Self {
    Self {
      phase,
      previous: WALK_PHASE.with(|cell| cell.replace(Some(phase))),
      previous_node: WALK_NODE.with(|cell| cell.replace(node)),
      start: std::time::Instant::now(),
    }
  }
}

#[cfg(test)]
impl Drop for WalkTimer {
  fn drop(&mut self) {
    WALK_PHASE.with(|cell| cell.set(self.previous));
    WALK_NODE.with(|cell| cell.set(self.previous_node));
    let nanos = self.start.elapsed().as_nanos();
    WALK_CENSUS.with(|census| {
      if let Some(census) = census.borrow_mut().as_mut() {
        census.entry((self.phase, usize::MAX, 0)).or_default().nanos += nanos;
      }
    });
  }
}

pub(crate) fn walk_phase<T>(phase: &'static str, node: usize, run: impl FnOnce() -> T) -> T {
  let _ = (phase, node);
  #[cfg(test)]
  let _timer = WalkTimer::start(phase, node);
  run()
}

#[cfg(test)]
fn record_walk(record: impl FnOnce(&'static str, &mut WalkCensus)) {
  if let Some(phase) = WALK_PHASE.with(std::cell::Cell::get) {
    WALK_CENSUS.with(|census| {
      if let Some(census) = census.borrow_mut().as_mut() {
        record(phase, census);
      }
    });
  }
}

#[cfg(test)]
pub(crate) fn without_merging_missing<T>(run: impl FnOnce() -> T) -> T {
  struct Restore(bool);
  impl Drop for Restore {
    fn drop(&mut self) {
      NO_MISSING_MERGE.with(|flag| flag.set(self.0));
    }
  }
  let _restore = Restore(NO_MISSING_MERGE.with(|flag| flag.replace(true)));
  run()
}

fn merge_missing_tables() -> bool {
  #[cfg(test)]
  if NO_MISSING_MERGE.with(std::cell::Cell::get) {
    return false;
  }
  true
}

/// The rows of a product of messages before they are multiplied: one per explicit site and one per state of every
/// group of ranges and of the default rows, each with the number of sites it stands for and the row of every message
/// there, ones where a message has no data. The product at any propagation of the messages is the sum over the rows of
/// `count * log(sum(prior * propagated rows))`, plus `log_lh`. A placement fits the lengths of its arms on them.
pub(crate) struct SiteRows {
  pub(crate) rows: Vec<SiteRow>,
  /// The log-likelihoods that the messages carry besides their rows.
  pub(crate) log_lh: f64,
}

pub(crate) struct SiteRow {
  pub(crate) count: f64,
  pub(crate) profiles: SmallVec<[SiteProfile; 3]>,
}

/// The rows of the product that `fn combine_messages()` would take of the messages, which it counts in the same way.
pub(crate) fn site_rows(
  composition: &Composition,
  messages: &[&SparseSeqDistribution],
  sites: &CandidateSites,
  alphabet: &Alphabet,
  sequence: &dyn NodeSeq,
  specs: impl IntoIterator<Item = GroupSpec>,
) -> Result<SiteRows, Report> {
  let n_states = alphabet.n_canonical();
  let ones: SiteProfile = smallvec![1.0; n_states];
  let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
  let mut weights = canonical
    .iter()
    .map(|&state| {
      composition
        .get(state)
        .map(ToF64Exact::to_f64_exact)
        .ok_or_else(|| make_internal_report!("Canonical state {state} has no count"))
    })
    .collect::<Result<SmallVec<[f64; INLINE_STATES]>, Report>>()?;
  let mut rows = vec![];
  for (spec, counts) in counted_groups(specs, sites, sequence, alphabet) {
    for (index, &state) in canonical.iter().enumerate() {
      if counts[index] == 0 {
        continue;
      }
      weights[index] -= counts[index].to_f64_exact();
      let profiles = spec
        .factors_of(messages.len())
        .enumerate()
        .map(|(message, factor)| match factor {
          Factor::Missing => ones.clone(),
          Factor::Default => messages[message].shared.default[state].dis.iter().copied().collect(),
          Factor::Group(group) => messages[message].shared.ranged.tables()[group].profiles[state]
            .dis
            .iter()
            .copied()
            .collect(),
        })
        .collect();
      rows.push(SiteRow {
        count: counts[index].to_f64_exact(),
        profiles,
      });
    }
  }
  for (pos, state, references) in sites.iter() {
    let profiles = izip!(messages, references)
      .map(|(message, reference)| {
        if let Some(var) = message.variable.get(pos) {
          var.dis.iter().copied().collect()
        } else {
          let shared = message.shared.at(pos);
          match *reference {
            Some(ref_state) if alphabet.is_canonical(ref_state) => shared[ref_state].dis.iter().copied().collect(),
            Some(_) => ones.clone(),
            None => shared[state].dis.iter().copied().collect(),
          }
        }
      })
      .collect();
    if let Some(index) = canonical.iter().position(|&c| c == state) {
      weights[index] -= 1.0;
    }
    rows.push(SiteRow { count: 1.0, profiles });
  }
  for (index, &state) in canonical.iter().enumerate() {
    if weights[index] < 0.0 {
      return Err(make_internal_report!("Shared sites exceed composition for {state}"));
    }
    if weights[index] > 0.0 {
      rows.push(SiteRow {
        count: weights[index],
        profiles: messages
          .iter()
          .map(|message| message.shared.default[state].dis.iter().copied().collect())
          .collect(),
      });
    }
  }
  Ok(SiteRows {
    rows,
    log_lh: messages.iter().map(|message| message.log_lh.value()).sum(),
  })
}

fn counted_groups<'a>(
  specs: impl IntoIterator<Item = GroupSpec> + 'a,
  sites: &CandidateSites,
  sequence: &'a dyn NodeSeq,
  alphabet: &'a Alphabet,
) -> impl Iterator<Item = (GroupSpec, SmallVec<[usize; INLINE_STATES]>)> + 'a {
  let mut specs = specs.into_iter().peekable();
  let listed = if specs.peek().is_some() {
    sites.iter().map(|(pos, _, _)| pos).collect_vec()
  } else {
    Vec::new()
  };
  specs.map(move |spec| {
    let counts = sequence.count_states(alphabet, &spec.ranges, &listed);
    (spec, counts)
  })
}

/// Groups of ranges on which every layer has the same factor: missing, one of its ranged tables, or its default. The
/// layers are the tables of the messages of a product, and may include layouts that only split the groups. Groups where
/// the preserved layer is missing are kept even if their rows equal the default rows; all others fold into the default
/// when their rows equal it.
pub(crate) fn group_specs<'a>(
  layers: &'a [&'a RangedTables],
  missing: &'a [&'a [(usize, usize)]],
  preserve: Option<usize>,
  exclude: &'a [(usize, usize)],
) -> impl Iterator<Item = GroupSpec> + 'a {
  debug_assert_eq!(layers.len(), missing.len());
  let mut events = Vec::new();
  for (index, (tables, ranges)) in izip!(layers, missing).enumerate() {
    for &(start, end) in ranges
      .iter()
      .chain(tables.tables().iter().flat_map(|table| table.ranges.iter()))
    {
      events.extend([(start, index), (end, index)]);
    }
  }
  if !events.is_empty() {
    for &(start, end) in exclude {
      events.extend([(start, layers.len()), (end, layers.len())]);
    }
  }
  events.sort_unstable();
  events.dedup();
  let mut factor_budget = events.len();
  let mut events = events.into_iter().peekable();
  let mut active = BTreeMap::new();
  let mut spans = std::iter::from_fn(move || {
    loop {
      let (start, index) = events.next()?;
      if index < layers.len() {
        if range_contains(missing[index], start) {
          active.insert(index, Factor::Missing);
        } else if let Some(group) = layers[index].index_at(start) {
          active.insert(index, Factor::Group(group));
        } else {
          active.remove(&index);
        }
      }
      let &(end, _) = events.peek()?;
      if start == end || active.is_empty() || range_contains(exclude, start) {
        continue;
      }
      let keep = preserve.is_some_and(|i| active.get(&i) == Some(&Factor::Missing));
      return Some(GroupSpec {
        ranges: vec![(start, end)],
        factors: active.iter().map(|(&i, &f)| (i, f)).collect(),
        keep,
      });
    }
  });
  let mut grouped: IndexMap<_, Vec<(usize, usize)>> = IndexMap::new();
  for span in spans.by_ref() {
    let cost = span.factors.len();
    let ranges = grouped.entry((span.factors, span.keep)).or_default();
    if ranges.is_empty() {
      factor_budget = factor_budget.saturating_sub(cost);
    }
    let (start, end) = span.ranges[0];
    match ranges.last_mut() {
      Some(last) if last.1 == start => last.1 = end,
      _ => ranges.push((start, end)),
    }
    if factor_budget == 0 {
      break;
    }
  }
  grouped
    .into_iter()
    .map(|((factors, keep), ranges)| GroupSpec { ranges, factors, keep })
    .chain(spans)
}

#[derive(Clone, Debug)]
pub(crate) struct GroupSpec {
  pub(crate) ranges: Vec<(usize, usize)>,
  pub(crate) factors: Vec<(usize, Factor)>,
  pub(crate) keep: bool,
}

impl GroupSpec {
  pub(crate) fn factors_of(&self, n_messages: usize) -> impl Iterator<Item = Factor> + '_ {
    let mut listed = self.factors.iter().peekable();
    (0..n_messages).map(move |message| {
      listed
        .next_if(|(index, _)| *index == message)
        .map_or(Factor::Default, |&(_, factor)| factor)
    })
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Factor {
  Missing,
  Default,
  Group(usize),
}

pub(crate) fn propagate_raw(exp_qt: &Array2<f64>, seq_dis: &SparseSeqDistribution) -> SparseSeqDistribution {
  SparseSeqDistribution {
    variable: propagate_variables(exp_qt, &seq_dis.variable),
    shared: seq_dis.shared.map_dis(|dis| propagate_site(exp_qt, dis)),
    log_lh: seq_dis.log_lh,
  }
}

/// The rows of a message on the given ranges, propagated along an edge as a conditional likelihood and normalized.
pub(crate) fn propagate_rows(
  message: &SparseSeqDistribution,
  ranges: &[(usize, usize)],
  exp_qt: &Array2<f64>,
) -> MissingRows {
  let transposed = exp_qt.t();
  MissingRows::restrict(message, ranges).map_dis(|dis| {
    let mut row = propagate_site_view(&transposed, dis);
    normalize_1d_inplace(aview_mut1(&mut row), 0.0);
    row
  })
}

/// The posterior rows on the given ranges where the conditional likelihood on the other side is one: the propagated
/// message times the prior.
pub(crate) fn posterior_rows(
  message: &SparseSeqDistribution,
  ranges: &[(usize, usize)],
  exp_qt: &Array2<f64>,
  pi: &Array1<f64>,
) -> MissingRows {
  propagate_rows(message, ranges, exp_qt).map_dis(|dis| {
    let mut row: SiteProfile = izip!(dis, pi).map(|(&value, &p)| value * p).collect();
    normalize_1d_inplace(aview_mut1(&mut row), 0.0);
    row
  })
}

fn propagate_variables(exp_qt: &Array2<f64>, variables: &VarPosMap) -> VarPosMap {
  let mut result = VarPosMap::with_capacity(variables.len());
  for (pos, var) in variables {
    result.insert_with(*pos, var.state, exp_qt.nrows(), |row| {
      propagate_into(exp_qt, var.dis, row);
    });
  }
  result
}

fn propagate_site_view(exp_qt: &ArrayView2<'_, f64>, profile: &[f64]) -> SiteProfile {
  let mut result = smallvec![0.0; exp_qt.nrows()];
  general_mat_vec_mul(1.0, exp_qt, &aview1(profile), 0.0, &mut aview_mut1(&mut result));
  result
}

fn propagate_site(exp_qt: &Array2<f64>, profile: &[f64]) -> SiteProfile {
  let mut result = smallvec![0.0; exp_qt.nrows()];
  propagate_into(exp_qt, profile, &mut result);
  result
}

fn propagate_into(exp_qt: &Array2<f64>, profile: &[f64], out: &mut [f64]) {
  general_mat_vec_mul(1.0, exp_qt, &aview1(profile), 0.0, &mut aview_mut1(out));
}

fn add_log(log_vec: &mut SiteProfile, log_values: impl Iterator<Item = f64>) {
  for (lv, lp) in izip!(log_vec.iter_mut(), log_values) {
    *lv += lp;
  }
}

/// Normalizes log values to log-probabilities in place and returns the log of the norm. Without any finite value, the
/// row becomes uniform and the norm is zero.
fn log_normalize_inplace(log_vec: &mut [f64]) -> f64 {
  let max = log_vec.iter().copied().fold(f64::NEG_INFINITY, f64::max);
  if !max.is_finite() {
    let uniform = -(log_vec.len().to_f64_exact()).ln();
    log_vec.fill(uniform);
    return f64::NEG_INFINITY;
  }
  let log_norm = max + log_vec.iter().map(|&v| (v - max).exp()).sum::<f64>().ln();
  for v in log_vec.iter_mut() {
    *v -= log_norm;
  }
  log_norm
}

pub(crate) fn normalize_1d_inplace(mut dis: ArrayViewMut1<'_, f64>, weight: f64) -> f64 {
  let norm = dis.sum();
  if norm > 0.0 && norm.is_finite() {
    dis /= norm;
    weight * norm.ln()
  } else {
    let uniform = 1.0 / dis.len().to_f64_exact();
    dis.fill(uniform);
    f64::NEG_INFINITY
  }
}

struct DefaultProduct {
  log_product: SiteProfile,
  dis: SiteProfile,
  log_norm: f64,
}
