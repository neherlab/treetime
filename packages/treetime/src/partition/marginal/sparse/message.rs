use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::sparse::candidate_sites::CandidateSites;
use crate::partition::marginal::sparse::partition::FoldTolerance;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::marginal::sparse::primitive_profile::{add_units, detail_scope, scope};
use crate::partition::storage::sparse::{
  INLINE_STATES, MissingRows, ProfileDict, ProfileMatch, RangedTables, SharedProfiles, SharedTables, SiteProfile,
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
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::array::softmax_with_log_norm::softmax_with_log_norm_inplace;
use treetime_utils::cast::ToF64Exact;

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

#[expect(
  clippy::large_enum_variant,
  reason = "kept inline in SmallVec to avoid an extra heap allocation per owned operand"
)]
enum LogTables<'a> {
  Borrowed(&'a SharedTables),
  Owned(SharedTables),
}

impl LogTables<'_> {
  #[inline]
  fn as_ref(&self) -> &SharedTables {
    match self {
      Self::Borrowed(tables) => tables,
      Self::Owned(tables) => tables,
    }
  }
}

fn operand_log_tables<'a>(operands: &[Operand<'a>], output: ProfileSpace) -> SmallVec<[LogTables<'a>; 2]> {
  detail_scope("LogTables", operands.len(), || {
    operands
      .iter()
      .map(|operand| {
        if operand.space == ProfileSpace::LogProbability && operand.operation == Operation::Multiply {
          LogTables::Borrowed(&operand.message.shared)
        } else {
          LogTables::Owned(
            operand
              .message
              .shared
              .map_dis(|profile| operand.log_row(output, profile)),
          )
        }
      })
      .collect()
  })
}

/// Computes the exact same `log_norm` as `softmax_with_log_norm_inplace` without normalizing the vector in place.
#[inline]
fn log_sum_exp(log_vec: &[f64]) -> f64 {
  if log_vec.is_empty() {
    return f64::NEG_INFINITY;
  }
  let mut max_val = f64::NEG_INFINITY;
  for &v in log_vec {
    if v.is_nan() {
      return f64::NAN;
    }
    if v > max_val {
      max_val = v;
    }
  }
  if max_val == f64::INFINITY {
    return f64::INFINITY;
  }
  if !max_val.is_finite() {
    return f64::NEG_INFINITY;
  }
  let mut shifted_sum = 0.0;
  for &v in log_vec {
    shifted_sum += (v - max_val).exp();
  }
  max_val + shifted_sum.ln()
}

struct ProductContext<'a> {
  operands: &'a [Operand<'a>],
  log_tables: &'a [LogTables<'a>],
  output: ProfileSpace,
  alphabet: &'a Alphabet,
  initial_log: &'a SiteProfile,
}

/// Evaluates one canonical state's unnormalized log-product row for a `GroupSpec`, using the
/// sparse delta against `base_log` when fewer than half the operands deviate and `base_log` is finite.
#[inline]
fn eval_group_row(ctx: &ProductContext<'_>, spec: &GroupSpec, state: AsciiChar, base_log: &[f64]) -> SiteProfile {
  let n_operands = ctx.operands.len();
  if spec.factors.len() * 2 < n_operands && base_log.iter().all(|x| x.is_finite()) {
    let mut dis = SiteProfile::from_slice(base_log);
    for &(message, factor) in &spec.factors {
      let tables = ctx.log_tables[message].as_ref();
      for (v, d) in dis.iter_mut().zip(&tables.default[state].dis) {
        *v -= d;
      }
      if let Factor::Group(group) = factor {
        add_log(&mut dis, tables.ranged.profile(group)[state].dis.iter().copied());
      }
    }
    dis
  } else {
    let mut dis = ctx.initial_log.clone();
    for (message, factor) in spec.factors_of(n_operands).enumerate() {
      let tables = ctx.log_tables[message].as_ref();
      match factor {
        Factor::Missing => {},
        Factor::Default => add_log(&mut dis, tables.default[state].dis.iter().copied()),
        Factor::Group(group) => add_log(&mut dis, tables.ranged.profile(group)[state].dis.iter().copied()),
      }
    }
    dis
  }
}

/// Evaluates one explicit site's unnormalized log-product row into `log_vec`.
#[inline]
fn eval_explicit_row(
  ctx: &ProductContext<'_>,
  pos: usize,
  state: AsciiChar,
  references: &[Option<AsciiChar>],
  log_vec: &mut SiteProfile,
) {
  log_vec.copy_from_slice(ctx.initial_log);
  for (index, (operand, reference)) in izip!(ctx.operands, references).enumerate() {
    if let Some(var) = operand.message.variable.get(pos) {
      operand.add_row(ctx.output, log_vec, var.dis);
    } else {
      let log_shared = ctx.log_tables[index].as_ref().at(pos);
      if let Some(ref_state) = *reference {
        if ctx.alphabet.is_canonical(ref_state) {
          add_log(log_vec, log_shared[ref_state].dis.iter().copied());
        }
      } else {
        add_log(log_vec, log_shared[state].dis.iter().copied());
      }
    }
  }
}

/// Monomorphized consumer for [`evaluate_product`], allowing scalar log-likelihood scoring and
/// materialized [`SparseSeqDistribution`] construction to share one traversal, row arithmetic,
/// count-weighted accounting, and instrumentation path.
trait ProductSink {
  type Output;
  type DefaultEntry;

  fn output_space(&self) -> ProfileSpace;
  fn skip_zero_count_group_rows(&self) -> bool;
  fn build_default(&self, log_product: SiteProfile) -> (Self::DefaultEntry, f64);
  fn default_log_product(entry: &Self::DefaultEntry) -> &[f64];

  fn begin_group(&mut self);
  fn on_group_state(&mut self, count: usize, dis: SiteProfile, default: &Self::DefaultEntry) -> f64;
  fn finish_group(&mut self, canonical: &[AsciiChar], ranges: Vec<(usize, usize)>);
  fn finish_groups(&mut self, sites: &CandidateSites);

  fn on_explicit(
    &mut self,
    pos: usize,
    state: AsciiChar,
    canonical_index: Option<usize>,
    log_vec: &mut SiteProfile,
    defaults: &[Self::DefaultEntry],
    alphabet: &Alphabet,
  ) -> f64;

  fn finish(
    self,
    canonical: &[AsciiChar],
    defaults: SmallVec<[Self::DefaultEntry; INLINE_STATES]>,
    log_lh: LogLh,
    sites_len: usize,
  ) -> Self::Output;
}

struct ScalarSink;

impl ProductSink for ScalarSink {
  type Output = LogLh;
  type DefaultEntry = SiteProfile;

  #[inline]
  fn output_space(&self) -> ProfileSpace {
    ProfileSpace::Probability
  }

  #[inline]
  fn skip_zero_count_group_rows(&self) -> bool {
    true
  }

  #[inline]
  fn build_default(&self, log_product: SiteProfile) -> (Self::DefaultEntry, f64) {
    let log_norm = log_sum_exp(&log_product);
    (log_product, log_norm)
  }

  #[inline]
  fn default_log_product(entry: &Self::DefaultEntry) -> &[f64] {
    entry
  }

  #[inline]
  fn begin_group(&mut self) {}

  #[inline]
  fn on_group_state(&mut self, _count: usize, dis: SiteProfile, _default: &Self::DefaultEntry) -> f64 {
    log_sum_exp(&dis)
  }

  #[inline]
  fn finish_group(&mut self, _canonical: &[AsciiChar], _ranges: Vec<(usize, usize)>) {}

  #[inline]
  fn finish_groups(&mut self, sites: &CandidateSites) {
    let _ = sites;
    #[cfg(test)]
    record_walk(|phase, census| {
      let entry = census.entry((phase, usize::MAX, 1)).or_default();
      entry.calls += 1;
      entry.explicit += sites.iter().count();
    });
  }

  #[inline]
  fn on_explicit(
    &mut self,
    _pos: usize,
    _state: AsciiChar,
    _canonical_index: Option<usize>,
    log_vec: &mut SiteProfile,
    _defaults: &[Self::DefaultEntry],
    _alphabet: &Alphabet,
  ) -> f64 {
    log_sum_exp(log_vec)
  }

  fn finish(
    self,
    _canonical: &[AsciiChar],
    _defaults: SmallVec<[Self::DefaultEntry; INLINE_STATES]>,
    log_lh: LogLh,
    sites_len: usize,
  ) -> Self::Output {
    let _ = sites_len;
    #[cfg(test)]
    {
      WORK_COUNTERS.with(|c| {
        if let Some(stats) = c.borrow_mut().as_mut() {
          stats.scalar_products += 1;
          stats.explicit_evals += sites_len;
        }
      });
      record_walk(|phase, _| {
        let node = WALK_NODE.with(std::cell::Cell::get);
        WALK_NODES.with(|nodes| {
          let mut nodes = nodes.borrow_mut();
          let entry = nodes.entry((phase, node)).or_default();
          entry[0] += 1;
          entry[1] += sites_len;
        });
      });
    }
    log_lh
  }
}

struct MaterializeSink {
  fold: FoldTolerance,
  group_fold: FoldTolerance,
  output: ProfileSpace,
  ranged_dict: Option<ProfileDict>,
  ranged_spans: Vec<(usize, usize, usize)>,
  raw_ranged_profiles: Vec<SharedProfiles>,
  group_rows: SmallVec<[SiteProfile; INLINE_STATES]>,
  group_keep: bool,
  ranged: RangedTables,
  variable: VarPosMap,
}

impl MaterializeSink {
  fn new(fold: FoldTolerance, output: ProfileSpace, explicit_capacity: usize) -> Self {
    let matcher = match output {
      ProfileSpace::Probability => product_merge_match(fold),
      ProfileSpace::LogProbability => merge_log_tables().then_some(ProfileMatch::ExactBits),
    };
    Self {
      fold,
      group_fold: group_default_fold(fold, output),
      output,
      ranged_dict: matcher.map(ProfileDict::new),
      ranged_spans: Vec::new(),
      raw_ranged_profiles: Vec::new(),
      group_rows: SmallVec::new(),
      group_keep: false,
      ranged: RangedTables::default(),
      variable: VarPosMap::with_capacity(explicit_capacity),
    }
  }
}

impl ProductSink for MaterializeSink {
  type Output = SparseSeqDistribution;
  type DefaultEntry = DefaultProduct;

  #[inline]
  fn output_space(&self) -> ProfileSpace {
    self.output
  }

  #[inline]
  fn skip_zero_count_group_rows(&self) -> bool {
    false
  }

  #[inline]
  fn build_default(&self, log_product: SiteProfile) -> (Self::DefaultEntry, f64) {
    let mut dis = log_product.clone();
    let log_norm = self.output.normalize(&mut dis);
    (DefaultProduct { log_product, dis }, log_norm)
  }

  #[inline]
  fn default_log_product(entry: &Self::DefaultEntry) -> &[f64] {
    &entry.log_product
  }

  #[inline]
  fn begin_group(&mut self) {
    self.group_rows.clear();
    self.group_keep = false;
  }

  #[inline]
  fn on_group_state(&mut self, count: usize, mut dis: SiteProfile, default: &Self::DefaultEntry) -> f64 {
    let log_norm = self.output.normalize(&mut dis);
    if count > 0 && !self.output.is_close(self.group_fold, &dis, &default.dis) {
      self.group_keep = true;
    }
    self.group_rows.push(dis);
    log_norm
  }

  fn finish_group(&mut self, canonical: &[AsciiChar], ranges: Vec<(usize, usize)>) {
    if !self.group_keep {
      return;
    }
    let mut profiles_kept = SharedProfiles::default();
    for (&state, dis) in izip!(canonical, self.group_rows.drain(..)) {
      profiles_kept.insert(state, dis);
    }
    let table_index = detail_scope("Dict", 1, || {
      if let Some(dict) = self.ranged_dict.as_mut() {
        let (id, merged) = dict.find_or_insert(profiles_kept);
        let _ = merged;
        #[cfg(test)]
        if merged && self.output == ProfileSpace::LogProbability {
          LOG_INTERNED_AWAY.with(|c| c.set(c.get() + 1));
        }
        id
      } else {
        let id = self.raw_ranged_profiles.len();
        self.raw_ranged_profiles.push(profiles_kept);
        id
      }
    });
    for (start, end) in ranges {
      self.ranged_spans.push((start, end, table_index));
    }
  }

  fn finish_groups(&mut self, sites: &CandidateSites) {
    let ranged_profiles = self
      .ranged_dict
      .take()
      .map_or_else(|| std::mem::take(&mut self.raw_ranged_profiles), ProfileDict::into_profiles);
    let ranged_len = ranged_profiles.len();
    let ranged_spans = std::mem::take(&mut self.ranged_spans);
    self.ranged = detail_scope("Index", ranged_len, || {
      RangedTables::from_unsorted_spans(ranged_profiles, ranged_spans)
    });
    let _ = sites;
    #[cfg(test)]
    record_walk(|phase, census| {
      let entry = census.entry((phase, usize::MAX, 1)).or_default();
      entry.calls += 1;
      entry.explicit += sites.iter().count();
      entry.tables += self.ranged.len();
    });
  }

  #[inline]
  fn on_explicit(
    &mut self,
    pos: usize,
    state: AsciiChar,
    canonical_index: Option<usize>,
    log_vec: &mut SiteProfile,
    defaults: &[Self::DefaultEntry],
    alphabet: &Alphabet,
  ) -> f64 {
    let log_norm = self.output.normalize(log_vec);
    let label = if let Some(index) = canonical_index {
      let group = self.ranged.index_at(pos);
      if group.is_none() && self.output.is_close(self.fold, log_vec, &defaults[index].dis) {
        return log_norm;
      }
      if let Some(group) = group
        && let Some(profile) = self.ranged.profile(group).get(state)
        && self.output.is_close(self.fold, log_vec, &profile.dis)
      {
        return log_norm;
      }
      state
    } else {
      alphabet.char(most_likely_state(&aview1(log_vec)).unwrap_or(0))
    };
    self.variable.insert(pos, label, log_vec);
    log_norm
  }

  fn finish(
    mut self,
    canonical: &[AsciiChar],
    defaults: SmallVec<[Self::DefaultEntry; INLINE_STATES]>,
    log_lh: LogLh,
    sites_len: usize,
  ) -> Self::Output {
    let mut default_profiles = SharedProfiles::default();
    for (&state, DefaultProduct { dis, .. }) in izip!(canonical, defaults) {
      default_profiles.insert(state, dis);
    }
    // One slot was reserved per candidate; folded candidates leave theirs unused.
    self.variable.compact();
    let seq_dis = SparseSeqDistribution {
      shared: SharedTables::with_ranged(default_profiles, self.ranged),
      variable: self.variable,
      log_lh,
    };
    let _ = sites_len;
    #[cfg(test)]
    {
      WORK_COUNTERS.with(|c| {
        if let Some(stats) = c.borrow_mut().as_mut() {
          stats.products += 1;
          stats.explicit_evals += sites_len;
          stats.explicit_kept += seq_dis.variable.len();
          stats.ranged_tables += seq_dis.shared.ranged.len();
          stats.ranged_spans += seq_dis.shared.ranged.spans().len();
        }
      });
      if self.output == ProfileSpace::Probability && !seq_dis.shared.ranged.is_empty() {
        record_shadow_product(&seq_dis.shared.default, &seq_dis.shared.ranged);
      }
      record_walk(|phase, _| {
        let node = WALK_NODE.with(std::cell::Cell::get);
        WALK_NODES.with(|nodes| {
          let mut nodes = nodes.borrow_mut();
          let entry = nodes.entry((phase, node)).or_default();
          entry[0] += 1;
          entry[1] += sites_len;
          entry[2] += seq_dis.variable.len();
        });
      });
    }
    seq_dis
  }
}

#[expect(clippy::too_many_arguments, reason = "shared product evaluator for scalar and materialized sinks")]
fn evaluate_product<S: ProductSink>(
  composition: &Composition,
  operands: &[Operand<'_>],
  sites: &CandidateSites,
  alphabet: &Alphabet,
  gtr_weight: Option<&Array1<f64>>,
  sequence: &dyn NodeSeq,
  specs: impl IntoIterator<Item = GroupSpec>,
  mut sink: S,
) -> Result<S::Output, Report> {
  if let Some(operand) = operands
    .iter()
    .find(|operand| operand.operation == Operation::Divide && !operand.message.log_lh.value().is_finite())
  {
    return make_error!(
      "Cannot divide a message with log-likelihood {} out of a product: the data have zero likelihood under the model",
      operand.message.log_lh.value()
    );
  }
  let output = sink.output_space();
  scope("Product", operands.len(), || {
    let n_states = alphabet.n_canonical();
    let mut log_lh: LogLh = operands.iter().map(Operand::log_lh).sum();
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    let mut weights: SmallVec<[f64; INLINE_STATES]> = canonical
      .iter()
      .map(|&state| {
        composition
          .get(state)
          .map(ToF64Exact::to_f64_exact)
          .ok_or_else(|| make_internal_report!("Canonical state {state} has no count"))
      })
      .collect::<Result<SmallVec<[f64; INLINE_STATES]>, Report>>()?;

    let initial_log: SiteProfile =
      gtr_weight.map_or_else(|| smallvec![0.0; n_states], |w| w.iter().map(|p| p.ln()).collect());
    let log_tables = operand_log_tables(operands, output);
    let ctx = ProductContext {
      operands,
      log_tables: &log_tables,
      output,
      alphabet,
      initial_log: &initial_log,
    };
    let mut default_entries: SmallVec<[S::DefaultEntry; INLINE_STATES]> = SmallVec::with_capacity(canonical.len());
    let mut default_norms: SmallVec<[f64; INLINE_STATES]> = SmallVec::with_capacity(canonical.len());
    detail_scope("Defaults", canonical.len(), || {
      for &state in &canonical {
        let mut dis = initial_log.clone();
        for tables in &log_tables {
          add_log(&mut dis, tables.as_ref().default[state].dis.iter().copied());
        }
        let (entry, log_norm) = sink.build_default(dis);
        default_entries.push(entry);
        default_norms.push(log_norm);
      }
    });

    for item in counted_groups(specs, sites, sequence, alphabet) {
      let (spec, counts) = item?;
      #[cfg(test)]
      {
        WORK_COUNTERS.with(|c| {
          if let Some(stats) = c.borrow_mut().as_mut() {
            stats.group_specs += 1;
          }
        });
        record_walk(|phase, census| {
          let with_data = spec
            .factors_of(operands.len())
            .filter(|factor| !matches!(factor, Factor::Missing))
            .count();
          let entry = census.entry((phase, with_data, operands.len())).or_default();
          entry.specs += 1;
          entry.sites += spec.ranges.iter().map(|&(start, end)| end - start).sum::<usize>();
        });
      }
      let eval_units = if sink.skip_zero_count_group_rows() {
        counts.iter().filter(|&&c| c > 0).count()
      } else {
        canonical.len()
      };
      sink.begin_group();
      scope("Evaluate", eval_units, || {
        for (index, (&state, default_entry)) in izip!(&canonical, &default_entries).enumerate() {
          let count = counts[index];
          if count == 0 && sink.skip_zero_count_group_rows() {
            continue;
          }
          let dis = eval_group_row(&ctx, &spec, state, S::default_log_product(default_entry));
          let log_norm = sink.on_group_state(count, dis, default_entry);
          if count > 0 {
            let count_f = count.to_f64_exact();
            log_lh += LogLh::new(count_f * log_norm);
            weights[index] -= count_f;
          }
        }
      });
      sink.finish_group(&canonical, spec.ranges);
    }
    sink.finish_groups(sites);

    scope("Explicit", sites.len(), || {
      let mut log_vec: SiteProfile = smallvec![0.0; n_states];
      for (pos, state, references) in sites.iter() {
        eval_explicit_row(&ctx, pos, state, references, &mut log_vec);
        let canonical_index = canonical.iter().position(|&c| c == state);
        let log_norm = sink.on_explicit(pos, state, canonical_index, &mut log_vec, &default_entries, alphabet);
        log_lh += LogLh::new(log_norm);
        if let Some(index) = canonical_index {
          weights[index] -= 1.0;
        }
      }
    });

    for (index, (&state, &log_norm)) in izip!(&canonical, &default_norms).enumerate() {
      if weights[index] < 0.0 {
        return Err(make_internal_report!("Shared sites exceed composition for {state}"));
      }
      if weights[index] > 0.0 {
        log_lh += LogLh::new(weights[index] * log_norm);
      }
    }
    Ok(sink.finish(&canonical, default_entries, log_lh, sites.len()))
  })
}

/// Evaluates the scalar log-likelihood of a probability-space message product without constructing output profile
/// tables, `ProfileDict`, `RangedTables`, or `VarPosMap`, skipping zero-count group rows. Bit-identical to
/// `combine_messages(..., ProfileSpace::Probability)?.log_lh` for canonical alphabets of up to 4 states, and
/// equivalent up to floating-point summation order (~1e-15) for larger alphabets where `ndarray::sum` unrolls.
pub(crate) fn combine_messages_log_lh(
  composition: &Composition,
  operands: &[Operand<'_>],
  sites: &CandidateSites,
  alphabet: &Alphabet,
  gtr_weight: Option<&Array1<f64>>,
  sequence: &dyn NodeSeq,
  specs: impl IntoIterator<Item = GroupSpec>,
) -> Result<LogLh, Report> {
  evaluate_product(
    composition,
    operands,
    sites,
    alphabet,
    gtr_weight,
    sequence,
    specs,
    ScalarSink,
  )
}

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
  evaluate_product(
    composition,
    operands,
    sites,
    alphabet,
    gtr_weight,
    sequence,
    specs,
    MaterializeSink::new(fold, output, sites.len()),
  )
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum ProductMergePolicy {
  /// Disable merging between distinct non-default ranged tables (keeps default and explicit folding unchanged).
  Off,
  /// Merge only bit-identical non-default ranged tables.
  Exact,
  /// Merge non-default ranged tables using the partition's probability fold tolerance (production default).
  Approximate,
  /// Merge non-default ranged tables using a custom probability tolerance independent of explicit-site folding.
  Tolerance(f64),
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PropagateMergePolicy {
  /// Disable post-propagation ranged table merging.
  Off,
  /// Merge bit-identical raw propagated tables (production default).
  ExactRaw,
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct WorkCounters {
  pub(crate) products: usize,
  pub(crate) scalar_products: usize,
  pub(crate) group_specs: usize,
  pub(crate) count_queries: usize,
  pub(crate) explicit_evals: usize,
  pub(crate) explicit_kept: usize,
  pub(crate) ranged_tables: usize,
  pub(crate) ranged_spans: usize,
}

#[cfg(test)]
pub(crate) const SHADOW_THRESHOLDS: [f64; 7] = [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2];

#[cfg(test)]
#[derive(Clone, Debug, Default)]
pub(crate) struct ShadowBucket {
  pub(crate) messages: usize,
  pub(crate) tables: usize,
  pub(crate) spans: usize,
  /// Cumulative tables collapsible (into default OR an earlier peer) at each threshold in `SHADOW_THRESHOLDS`.
  pub(crate) collapsible_any: [usize; 7],
  /// Cumulative tables collapsible into `default` at each threshold.
  pub(crate) collapsible_default: [usize; 7],
  /// Cumulative tables collapsible at `0.1 / length`.
  pub(crate) collapsible_scaled: usize,
  pub(crate) collapsible_scaled_default: usize,
}

#[cfg(test)]
#[derive(Clone, Debug, Default)]
pub(crate) struct ShadowFoldCensus {
  pub(crate) scaled_tol: f64,
  pub(crate) by_phase: BTreeMap<&'static str, ShadowBucket>,
  pub(crate) propagated: ShadowBucket,
}

#[cfg(test)]
thread_local! {
  static NO_LOG_INTERNING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
  static LOG_INTERNED_AWAY: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
  static PRODUCT_MERGE_POLICY: std::cell::Cell<ProductMergePolicy> =
    const { std::cell::Cell::new(ProductMergePolicy::Approximate) };
  static GROUP_DEFAULT_TOL: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
  static PROPAGATE_MERGE_POLICY: std::cell::Cell<PropagateMergePolicy> =
    const { std::cell::Cell::new(PropagateMergePolicy::ExactRaw) };
  static WORK_COUNTERS: std::cell::RefCell<Option<WorkCounters>> = const { std::cell::RefCell::new(None) };
  static SHADOW_CENSUS: std::cell::RefCell<Option<ShadowFoldCensus>> = const { std::cell::RefCell::new(None) };
}

#[cfg(test)]
pub(crate) fn with_merge_policies<T>(
  product: ProductMergePolicy,
  propagate: PropagateMergePolicy,
  run: impl FnOnce() -> T,
) -> T {
  with_group_fold_policies(None, product, propagate, run)
}

#[cfg(test)]
pub(crate) fn with_group_fold_policies<T>(
  group_default_tol: Option<f64>,
  product: ProductMergePolicy,
  propagate: PropagateMergePolicy,
  run: impl FnOnce() -> T,
) -> T {
  struct Restore(Option<f64>, ProductMergePolicy, PropagateMergePolicy);
  impl Drop for Restore {
    fn drop(&mut self) {
      GROUP_DEFAULT_TOL.with(|t| t.set(self.0));
      PRODUCT_MERGE_POLICY.with(|p| p.set(self.1));
      PROPAGATE_MERGE_POLICY.with(|p| p.set(self.2));
    }
  }
  let _restore = Restore(
    GROUP_DEFAULT_TOL.with(|t| t.replace(group_default_tol)),
    PRODUCT_MERGE_POLICY.with(|p| p.replace(product)),
    PROPAGATE_MERGE_POLICY.with(|p| p.replace(propagate)),
  );
  run()
}

#[cfg(test)]
pub(crate) fn with_work_counters<T>(run: impl FnOnce() -> T) -> (T, WorkCounters) {
  let prev = WORK_COUNTERS.with(|c| c.borrow_mut().replace(WorkCounters::default()));
  let result = run();
  let stats = WORK_COUNTERS
    .with(|c| {
      let taken = c.borrow_mut().take().unwrap_or_default();
      *c.borrow_mut() = prev;
      taken
    });
  (result, stats)
}

#[cfg(test)]
pub(crate) fn with_shadow_fold_census<T>(scaled_tol: f64, run: impl FnOnce() -> T) -> (T, ShadowFoldCensus) {
  let prev = SHADOW_CENSUS.with(|c| {
    c.borrow_mut().replace(ShadowFoldCensus {
      scaled_tol,
      ..ShadowFoldCensus::default()
    })
  });
  let result = run();
  let census = SHADOW_CENSUS.with(|c| {
    let taken = c.borrow_mut().take().unwrap_or_default();
    *c.borrow_mut() = prev;
    taken
  });
  (result, census)
}

#[cfg(test)]
fn profile_distance(a: &SharedProfiles, b: &SharedProfiles) -> f64 {
  if a.len() != b.len() {
    return f64::INFINITY;
  }
  let mut max_diff = 0.0_f64;
  for (x, y) in izip!(a.iter(), b.iter()) {
    if x.state != y.state || x.dis.len() != y.dis.len() {
      return f64::INFINITY;
    }
    for (&u, &v) in izip!(&x.dis, &y.dis) {
      if (u == 0.0) != (v == 0.0) {
        return f64::INFINITY;
      }
      max_diff = max_diff.max((u - v).abs());
    }
  }
  max_diff
}

#[cfg(test)]
fn normalized_profiles(profiles: &SharedProfiles) -> SharedProfiles {
  profiles.map_dis(|row| {
    let sum: f64 = row.iter().sum();
    if sum > 0.0 && sum.is_finite() {
      row.iter().map(|&v| v / sum).collect()
    } else {
      row.clone()
    }
  })
}

#[cfg(test)]
fn accumulate_shadow_bucket(
  bucket: &mut ShadowBucket,
  default: &SharedProfiles,
  tables: &[SharedProfiles],
  spans: usize,
  scaled_tol: f64,
) {
  bucket.messages += 1;
  bucket.tables += tables.len();
  bucket.spans += spans;
  // Track surviving representatives independently per threshold so folded tables cannot chain matches.
  let mut survivors: [Vec<usize>; 7] = std::array::from_fn(|_| Vec::new());
  let mut scaled_survivors: Vec<usize> = Vec::new();
  for (i, table) in tables.iter().enumerate() {
    let d_def = profile_distance(table, default);
    for (k, &tol) in SHADOW_THRESHOLDS.iter().enumerate() {
      if d_def <= tol {
        bucket.collapsible_default[k] += 1;
        bucket.collapsible_any[k] += 1;
      } else if survivors[k]
        .iter()
        .any(|&rep| profile_distance(table, &tables[rep]) <= tol)
      {
        bucket.collapsible_any[k] += 1;
      } else {
        survivors[k].push(i);
      }
    }
    if d_def <= scaled_tol {
      bucket.collapsible_scaled_default += 1;
      bucket.collapsible_scaled += 1;
    } else if scaled_survivors
      .iter()
      .any(|&rep| profile_distance(table, &tables[rep]) <= scaled_tol)
    {
      bucket.collapsible_scaled += 1;
    } else {
      scaled_survivors.push(i);
    }
  }
}

#[cfg(test)]
fn record_shadow_product(default: &SharedProfiles, ranged: &RangedTables) {
  SHADOW_CENSUS.with(|c| {
    if let Some(census) = c.borrow_mut().as_mut() {
      let phase = WALK_PHASE.with(std::cell::Cell::get).unwrap_or("pass");
      let scaled_tol = census.scaled_tol;
      let bucket = census.by_phase.entry(phase).or_default();
      accumulate_shadow_bucket(bucket, default, ranged.profiles(), ranged.spans().len(), scaled_tol);
    }
  });
}

#[cfg(test)]
fn record_shadow_propagated(default: &SharedProfiles, ranged: &RangedTables) {
  SHADOW_CENSUS.with(|c| {
    if let Some(census) = c.borrow_mut().as_mut() {
      let norm_def = normalized_profiles(default);
      let norm_tables: Vec<SharedProfiles> = ranged.profiles().iter().map(normalized_profiles).collect();
      let scaled_tol = census.scaled_tol;
      accumulate_shadow_bucket(
        &mut census.propagated,
        &norm_def,
        &norm_tables,
        ranged.spans().len(),
        scaled_tol,
      );
    }
  });
}

fn group_default_fold(fold: FoldTolerance, output: ProfileSpace) -> FoldTolerance {
  let _ = output;
  #[cfg(test)]
  if output == ProfileSpace::Probability
    && let Some(tol) = GROUP_DEFAULT_TOL.with(std::cell::Cell::get)
  {
    return FoldTolerance { absolute: tol, ..fold };
  }
  fold
}

pub(crate) fn product_merge_match(fold: FoldTolerance) -> Option<ProfileMatch> {
  #[cfg(test)]
  match PRODUCT_MERGE_POLICY.with(std::cell::Cell::get) {
    ProductMergePolicy::Off => return None,
    ProductMergePolicy::Exact => return Some(ProfileMatch::ExactBits),
    ProductMergePolicy::Approximate => {},
    ProductMergePolicy::Tolerance(tol) => {
      return Some(ProfileMatch::for_probability(FoldTolerance {
        absolute: tol,
        ..fold
      }));
    },
  }
  Some(ProfileMatch::for_probability(fold))
}

fn propagate_merge_enabled() -> bool {
  #[cfg(test)]
  if PROPAGATE_MERGE_POLICY.with(std::cell::Cell::get) == PropagateMergePolicy::Off {
    return false;
  }
  true
}

#[cfg(test)]
pub(crate) fn take_log_interned_away() -> usize {
  LOG_INTERNED_AWAY.with(|c| c.replace(0))
}

#[cfg(test)]
pub(crate) fn without_log_interning<T>(run: impl FnOnce() -> T) -> T {
  struct Restore(bool);
  impl Drop for Restore {
    fn drop(&mut self) {
      NO_LOG_INTERNING.with(|flag| flag.set(self.0));
    }
  }
  let _restore = Restore(NO_LOG_INTERNING.with(|flag| flag.replace(true)));
  run()
}

fn merge_log_tables() -> bool {
  #[cfg(test)]
  if NO_LOG_INTERNING.with(std::cell::Cell::get) {
    return false;
  }
  true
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
  scope("Gather", sites.len(), || {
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
    for item in counted_groups(specs, sites, sequence, alphabet) {
      let (spec, counts) = item?;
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
            Factor::Group(group) => messages[message].shared.ranged.profile(group)[state]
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
  })
}

fn counted_groups<'a>(
  specs: impl IntoIterator<Item = GroupSpec> + 'a,
  sites: &CandidateSites,
  sequence: &'a dyn NodeSeq,
  alphabet: &'a Alphabet,
) -> impl Iterator<Item = Result<(GroupSpec, SmallVec<[usize; INLINE_STATES]>), Report>> + 'a {
  let mut specs = specs.into_iter().peekable();
  let listed = if specs.peek().is_some() {
    sites.iter().map(|(pos, _, _)| pos).collect_vec()
  } else {
    Vec::new()
  };
  specs.map(move |spec| {
    #[cfg(test)]
    WORK_COUNTERS.with(|c| {
      if let Some(stats) = c.borrow_mut().as_mut() {
        stats.count_queries += 1;
      }
    });
    let counts = scope("Counts", spec.ranges.len(), || {
      sequence.count_states(alphabet, &spec.ranges, &listed)
    })?;
    Ok((spec, counts))
  })
}

/// Groups of ranges on which every layer has the same factor: missing, one of its ranged tables, or its default.
pub(crate) fn group_specs<'a>(
  layers: &'a [&'a RangedTables],
  missing: &'a [&'a [(usize, usize)]],
  exclude: &'a [(usize, usize)],
) -> impl Iterator<Item = GroupSpec> + 'a {
  debug_assert_eq!(layers.len(), missing.len());
  let (grouped, spans) = scope("Sweep", 0, || {
    let mut cursors: SmallVec<[LayerCursor<'a>; 4]> = SmallVec::new();
    let mut total_spans = 0_usize;
    for (layer_idx, (tables, ranges)) in izip!(layers, missing).enumerate() {
      let spans = tables.spans();
      if spans.is_empty() && ranges.is_empty() {
        continue;
      }
      total_spans += spans.len() + ranges.len();
      cursors.push(LayerCursor {
        layer_idx,
        spans,
        missing: ranges,
        span_idx: 0,
        miss_idx: 0,
        current: Factor::Default,
        next_change: 0,
      });
    }
    let mut factor_budget = 2 * (total_spans + usize::from(total_spans > 0) * exclude.len());
    let mut spans = CursorSweep::new(cursors, exclude);
    let mut grouped: IndexMap<SmallVec<[(usize, Factor); 4]>, Vec<(usize, usize)>> = IndexMap::new();
    let mut emitted = 0_usize;
    for span in spans.by_ref() {
      emitted += 1;
      let cost = span.factors.len();
      let ranges = grouped.entry(span.factors).or_default();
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
    add_units(emitted);
    (grouped, spans)
  });
  grouped
    .into_iter()
    .map(|(factors, ranges)| GroupSpec { ranges, factors })
    .chain(spans)
}

#[derive(Clone, Copy)]
struct LayerCursor<'a> {
  layer_idx: usize,
  spans: &'a [(usize, usize, usize)],
  missing: &'a [(usize, usize)],
  span_idx: usize,
  miss_idx: usize,
  current: Factor,
  next_change: usize,
}

impl LayerCursor<'_> {
  #[inline]
  fn advance_to(&mut self, pos: usize) {
    while self.miss_idx < self.missing.len() && self.missing[self.miss_idx].1 <= pos {
      self.miss_idx += 1;
    }
    while self.span_idx < self.spans.len() && self.spans[self.span_idx].1 <= pos {
      self.span_idx += 1;
    }
    if let Some(&(ms, me)) = self.missing.get(self.miss_idx)
      && ms <= pos
    {
      self.current = Factor::Missing;
      self.next_change = me;
      return;
    }
    let next_miss = self.missing.get(self.miss_idx).map_or(usize::MAX, |&(s, _)| s);
    if let Some(&(ss, se, id)) = self.spans.get(self.span_idx)
      && ss <= pos
    {
      self.current = Factor::Group(id);
      self.next_change = se.min(next_miss);
    } else {
      let next_span = self.spans.get(self.span_idx).map_or(usize::MAX, |&(s, _, _)| s);
      self.current = Factor::Default;
      self.next_change = next_span.min(next_miss);
    }
  }
}

enum SweepMode {
  Empty,
  Small,
  Wide {
    heap: BinaryHeap<Reverse<(usize, usize)>>,
    active: BTreeMap<usize, Factor>,
  },
}

struct CursorSweep<'a> {
  cursors: SmallVec<[LayerCursor<'a>; 4]>,
  exclude: &'a [(usize, usize)],
  exc_idx: usize,
  pos: usize,
  mode: SweepMode,
}

impl<'a> CursorSweep<'a> {
  fn new(mut cursors: SmallVec<[LayerCursor<'a>; 4]>, exclude: &'a [(usize, usize)]) -> Self {
    let mode = if cursors.is_empty() {
      SweepMode::Empty
    } else if cursors.len() <= 8 {
      for cursor in &mut cursors {
        cursor.advance_to(0);
      }
      SweepMode::Small
    } else {
      let mut heap = BinaryHeap::with_capacity(cursors.len());
      let mut active = BTreeMap::new();
      for (idx, cursor) in cursors.iter_mut().enumerate() {
        cursor.advance_to(0);
        if cursor.current != Factor::Default {
          active.insert(cursor.layer_idx, cursor.current);
        }
        if cursor.next_change < usize::MAX {
          heap.push(Reverse((cursor.next_change, idx)));
        }
      }
      SweepMode::Wide { heap, active }
    };
    Self {
      cursors,
      exclude,
      exc_idx: 0,
      pos: 0,
      mode,
    }
  }
}

impl Iterator for CursorSweep<'_> {
  type Item = GroupSpec;

  fn next(&mut self) -> Option<Self::Item> {
    let exclude = self.exclude;
    let exc_idx = &mut self.exc_idx;
    let pos = &mut self.pos;
    let cursors = &mut self.cursors;
    match &mut self.mode {
      SweepMode::Empty => None,
      SweepMode::Small => loop {
        while *exc_idx < exclude.len() && exclude[*exc_idx].1 <= *pos {
          *exc_idx += 1;
        }
        if let Some(&(es, ee)) = exclude.get(*exc_idx)
          && es <= *pos
        {
          *pos = ee;
          continue;
        }
        let mut next_change = usize::MAX;
        let mut any_active = false;
        for cursor in cursors.iter_mut() {
          if cursor.next_change <= *pos {
            cursor.advance_to(*pos);
          }
          next_change = next_change.min(cursor.next_change);
          if cursor.current != Factor::Default {
            any_active = true;
          }
        }
        if next_change == usize::MAX {
          return None;
        }
        if !any_active {
          *pos = next_change;
          continue;
        }
        let next_exc = exclude.get(*exc_idx).map_or(usize::MAX, |&(s, _)| s);
        let end = next_change.min(next_exc);
        let start = *pos;
        *pos = end;
        if start < end {
          let mut factors = SmallVec::new();
          for cursor in cursors.iter() {
            if cursor.current != Factor::Default {
              factors.push((cursor.layer_idx, cursor.current));
            }
          }
          return Some(GroupSpec {
            ranges: vec![(start, end)],
            factors,
          });
        }
      },
      SweepMode::Wide { heap, active } => loop {
        while let Some(&Reverse((t, idx))) = heap.peek()
          && t <= *pos
        {
          heap.pop();
          let cursor = &mut cursors[idx];
          cursor.advance_to(*pos);
          if cursor.current == Factor::Default {
            active.remove(&cursor.layer_idx);
          } else {
            active.insert(cursor.layer_idx, cursor.current);
          }
          if cursor.next_change < usize::MAX {
            heap.push(Reverse((cursor.next_change, idx)));
          }
        }
        let &Reverse((next_t, _)) = heap.peek()?;
        if active.is_empty() {
          *pos = next_t;
          continue;
        }
        while *exc_idx < exclude.len() && exclude[*exc_idx].1 <= *pos {
          *exc_idx += 1;
        }
        if let Some(&(es, ee)) = exclude.get(*exc_idx)
          && es <= *pos
        {
          *pos = ee;
          continue;
        }
        let next_exc = exclude.get(*exc_idx).map_or(usize::MAX, |&(s, _)| s);
        let end = next_t.min(next_exc);
        let start = *pos;
        *pos = end;
        if start < end {
          let factors: SmallVec<[(usize, Factor); 4]> = active.iter().map(|(&i, &f)| (i, f)).collect();
          return Some(GroupSpec {
            ranges: vec![(start, end)],
            factors,
          });
        }
      },
    }
  }
}

#[derive(Clone, Debug)]
pub(crate) struct GroupSpec {
  pub(crate) ranges: Vec<(usize, usize)>,
  pub(crate) factors: SmallVec<[(usize, Factor); 4]>,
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
  scope("Propagate", seq_dis.variable.len(), || {
    let default = seq_dis.shared.default.map_dis(|dis| propagate_site(exp_qt, dis));
    let ranged = if seq_dis.shared.ranged.is_empty() {
      RangedTables::default()
    } else if propagate_merge_enabled() {
      propagate_ranged_exact(exp_qt, &default, &seq_dis.shared.ranged)
    } else {
      seq_dis.shared.ranged.map_dis(|dis| propagate_site(exp_qt, dis))
    };
    #[cfg(test)]
    if !ranged.is_empty() {
      record_shadow_propagated(&default, &ranged);
    }
    SparseSeqDistribution {
      variable: propagate_variables(exp_qt, &seq_dis.variable),
      shared: SharedTables::with_ranged(default, ranged),
      log_lh: seq_dis.log_lh,
    }
  })
}

/// Propagates ranged tables and merges any table whose raw propagated rows are bit-identical to `default` or to an
/// earlier ranged table, coalescing adjacent spans without changing any likelihood scale (`Delta B = 0`).
fn propagate_ranged_exact(
  exp_qt: &Array2<f64>,
  default: &SharedProfiles,
  ranged: &RangedTables,
) -> RangedTables {
  let default_bits = default
    .iter()
    .next()
    .and_then(|p| p.dis.first())
    .map(|v| v.to_bits());
  let matches_default = |prop: &SharedProfiles| -> bool {
    let prop_bits = prop.iter().next().and_then(|p| p.dis.first()).map(|v| v.to_bits());
    prop_bits == default_bits && ProfileMatch::ExactBits.matches(prop, default)
  };
  if ranged.len() == 1 {
    let propagated = ranged.profile(0).map_dis(|dis| propagate_site(exp_qt, dis));
    return if matches_default(&propagated) {
      RangedTables::default()
    } else {
      ranged.with_same_spans(vec![propagated])
    };
  }
  let mut dict = ProfileDict::new(ProfileMatch::ExactBits);
  let mut remap: SmallVec<[Option<usize>; 8]> = SmallVec::with_capacity(ranged.len());
  let mut any_changed = false;
  for profiles in ranged.profiles() {
    let propagated = profiles.map_dis(|dis| propagate_site(exp_qt, dis));
    if matches_default(&propagated) {
      remap.push(None);
      any_changed = true;
    } else {
      let (id, merged) = dict.find_or_insert(propagated);
      remap.push(Some(id));
      if merged {
        any_changed = true;
      }
    }
  }
  let new_profiles = dict.into_profiles();
  if !any_changed {
    return ranged.with_same_spans(new_profiles);
  }
  if new_profiles.is_empty() {
    return RangedTables::default();
  }
  let new_spans: Vec<(usize, usize, usize)> = ranged
    .spans()
    .iter()
    .filter_map(|&(start, end, id)| remap[id].map(|new_id| (start, end, new_id)))
    .collect();
  RangedTables::from_sorted_spans(new_profiles, new_spans)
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
}
