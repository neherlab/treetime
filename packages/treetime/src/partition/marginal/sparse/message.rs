use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::normalize::divide_out_value;
use crate::partition::marginal::sparse::candidate_sites::CandidateSites;
use crate::partition::storage::sparse::{
  FixedProfiles, INLINE_STATES, PartialGroup, PartialGroups, SiteProfile, SiteScales, SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::linalg::general_mat_vec_mul;
use ndarray::{Array1, Array2, ArrayViewMut1, aview_mut1, aview1};
use smallvec::{SmallVec, smallvec};
use treetime_primitives::{AsciiChar, LogLh, Seq};
use treetime_utils::array::softmax_with_log_norm::softmax_with_log_norm_inplace;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;

/// A site is stored implicitly when every entry of its profile matches the shared profile of its state to this
/// relative tolerance, so that division by another message, as the forward pass does, keeps the error relative
pub(crate) const FOLD_RELATIVE_TOL: f64 = 1e-3;
/// Probabilities below this floor are not compared relatively: their relative error is rounding noise
pub(crate) const FOLD_FLOOR: f64 = 1e-12;

pub(crate) fn combine_messages(
  composition: &Composition,
  messages: &[&SparseSeqDistribution],
  sites: &CandidateSites,
  alphabet: &Alphabet,
  gtr_weight: Option<&Array1<f64>>,
  scale_inputs: Option<ScaleInputs<'_>>,
  groups: Option<GroupInputs<'_>>,
) -> Result<SparseSeqDistribution, Report> {
  let n_states = alphabet.n_canonical();
  let mut seq_dis = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(sites.len()),
    fixed: FixedProfiles::default(),
    log_lh: messages.iter().map(|m| m.log_lh).sum(),
    scales: SiteScales::default(),
    partial: PartialGroups::default(),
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
  let log_fixed: SmallVec<[FixedProfiles; 2]> = messages
    .iter()
    .map(|msg| msg.fixed.map_dis(|profile| profile.iter().map(|p| p.ln()).collect()))
    .collect();
  let shared: SmallVec<[SharedProfile; INLINE_STATES]> = canonical
    .iter()
    .map(|&state| {
      let mut dis = initial_log.clone();
      for log_fixed in &log_fixed {
        add_log(&mut dis, log_fixed[state].dis.iter().copied());
      }
      let log_norm = softmax_with_log_norm_inplace(aview_mut1(&mut dis));
      SharedProfile { dis, log_norm }
    })
    .collect();
  let log_partial: SmallVec<[Vec<FixedProfiles>; 2]> = messages
    .iter()
    .map(|msg| {
      msg
        .partial
        .iter()
        .map(|group| group.fixed.map_dis(|profile| profile.iter().map(|p| p.ln()).collect()))
        .collect()
    })
    .collect();
  let log_fixed_at = |index: usize, pos: usize| -> &FixedProfiles {
    messages[index]
      .group_at(pos)
      .map_or(&log_fixed[index], |group| &log_partial[index][group])
  };
  let mut scales = scale_inputs.map(|inputs| SiteScaleBuilder::new(inputs, messages, &canonical, &shared, sites.len()));

  for (pos, state, references) in sites.iter() {
    let mut log_vec = initial_log.clone();
    let mut child_variable = SmallVec::<[bool; 4]>::new();

    for (index, (msg, reference)) in izip!(messages, references).enumerate() {
      let log_fixed = log_fixed_at(index, pos);
      let variable = msg.variable.get(pos);
      if scales.is_some() {
        child_variable.push(variable.is_some());
      }
      if let Some(var) = variable {
        add_log(&mut log_vec, var.dis.iter().map(|p| p.ln()));
      } else if let Some(ref_state) = *reference {
        if alphabet.is_canonical(ref_state) {
          add_log(&mut log_vec, log_fixed[ref_state].dis.iter().copied());
        }
      } else {
        add_log(&mut log_vec, log_fixed[state].dis.iter().copied());
      }
    }

    let log_norm = softmax_with_log_norm_inplace(aview_mut1(&mut log_vec));
    let dis = log_vec;
    seq_dis.log_lh += LogLh::new(log_norm);
    let index = canonical.iter().position(|&c| c == state);
    if let Some(index) = index {
      weights[index] -= 1.0;
    }

    let is_shared = index.is_some_and(|index| is_close_profile(&dis, &shared[index].dis));
    if !is_shared {
      let label = if let Some(index) = index {
        kept_counts[index] = kept_counts[index].saturating_sub(1);
        state
      } else {
        alphabet.char(most_likely_state(&aview1(&dis)).unwrap_or(0))
      };
      seq_dis.variable.insert(pos, label, &dis);
    }
    if let Some(scales) = &mut scales {
      scales.push(messages, alphabet, pos, log_norm, &child_variable, !is_shared);
    }
  }

  if let Some(GroupInputs { sequence, specs }) = groups {
    // The sites evaluated one by one count apart in the log-likelihood; only those kept as variable leave the group
    let evaluated = sites.iter().map(|(pos, _, _)| pos).collect::<Vec<_>>();
    let listed = seq_dis.variable.keys().copied().collect::<Vec<_>>();
    for spec in specs {
      let counts = count_states(alphabet, sequence, &spec.ranges, &evaluated);
      let profiles = canonical
        .iter()
        .map(|&state| {
          let mut dis = initial_log.clone();
          for (message, factor) in spec.factors.iter().enumerate() {
            match *factor {
              Factor::Missing => {},
              Factor::Default => add_log(&mut dis, log_fixed[message][state].dis.iter().copied()),
              Factor::Group(group) => add_log(&mut dis, log_partial[message][group][state].dis.iter().copied()),
            }
          }
          let log_norm = softmax_with_log_norm_inplace(aview_mut1(&mut dis));
          (dis, log_norm)
        })
        .collect_vec();
      // A group folds into the default profiles only where it matches them, as a single site does
      let keep = spec.keep
        || izip!(&profiles, &shared, &counts)
          .any(|((dis, _), shared, &count)| count > 0 && !is_close_profile(dis, &shared.dis));
      let stored = if keep {
        count_states(alphabet, sequence, &spec.ranges, &listed)
      } else {
        SmallVec::new()
      };
      let mut fixed = FixedProfiles::default();
      for (index, (&state, (dis, log_norm))) in izip!(&canonical, profiles).enumerate() {
        let count = counts[index];
        seq_dis.log_lh += LogLh::new(count.to_f64_exact() * log_norm);
        weights[index] -= count.to_f64_exact();
        if keep {
          kept_counts[index] = kept_counts[index].saturating_sub(stored[index]);
          fixed.insert(state, stored[index], dis);
        }
      }
      if keep {
        seq_dis.partial.push(PartialGroup {
          ranges: spec.ranges.clone(),
          fixed,
        });
      }
    }
  }

  for (index, (&state, SharedProfile { dis, log_norm })) in izip!(&canonical, shared).enumerate() {
    seq_dis.log_lh += LogLh::new(weights[index] * log_norm);
    seq_dis.fixed.insert(state, kept_counts[index], dis);
  }
  if let Some(scales) = scales {
    seq_dis.scales = scales.finish();
  }
  Ok(seq_dis)
}

/// Where the factor of one message at the sites of a group comes from
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Factor {
  /// The message has no data at these sites
  Missing,
  Default,
  /// The partial group of this index of the message
  Group(usize),
}

/// Unlisted sites that do not take the product of the default profiles of the messages
#[derive(Clone, Debug)]
pub(crate) struct GroupSpec {
  pub(crate) ranges: Vec<(usize, usize)>,
  pub(crate) factors: SmallVec<[Factor; 4]>,
  /// The sites keep their own profile as a partial group of the result even where it matches the default profiles;
  /// otherwise they do so only where it does not, and else count with their own product in the log-likelihood and
  /// are stored with the default profile of their state
  pub(crate) keep: bool,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct GroupInputs<'a> {
  /// The sequence of the node, whose states count the sites of each group
  pub(crate) sequence: &'a Seq,
  pub(crate) specs: &'a [GroupSpec],
}

/// The groups of sites where the messages differ from their defaults: where a message has no data (the `missing`
/// ranges of each message) or where it has a partial group. Sites in `exclude` belong to no group. A group is kept
/// whatever its profile when it is a partial group of a message whose groups are kept; every other group, also one
/// where a message has no data, is kept only where its profile leaves the fold tolerance of the default profiles.
/// Where no message has data, the group takes the initial profile (the prior, or uniform).
pub(crate) fn group_specs(
  messages: &[&SparseSeqDistribution],
  missing: &[&[(usize, usize)]],
  keep_groups_of: &[bool],
  exclude: &[(usize, usize)],
) -> Vec<GroupSpec> {
  let mut bounds = Vec::new();
  for (message, missing) in izip!(messages, missing) {
    for ranges in std::iter::once(*missing).chain(message.partial.iter().map(|group| group.ranges.as_slice())) {
      for &(start, end) in ranges {
        bounds.push(start);
        bounds.push(end);
      }
    }
  }
  if let (Some(&first), Some(&last)) = (bounds.iter().min(), bounds.iter().max()) {
    for &(start, end) in exclude {
      if end > first && start < last {
        bounds.push(start.max(first));
        bounds.push(end.min(last));
      }
    }
  }
  bounds.sort_unstable();
  bounds.dedup();
  let mut specs: Vec<GroupSpec> = Vec::new();
  for (&start, &end) in bounds.iter().tuple_windows() {
    if range_contains(exclude, start) {
      continue;
    }
    let factors: SmallVec<[Factor; 4]> = izip!(messages, missing)
      .map(|(message, missing)| {
        if range_contains(missing, start) {
          Factor::Missing
        } else {
          message.group_at(start).map_or(Factor::Default, Factor::Group)
        }
      })
      .collect();
    if factors.iter().all(|factor| *factor == Factor::Default) {
      continue;
    }
    let keep = izip!(&factors, keep_groups_of).any(|(factor, &keep)| keep && matches!(factor, Factor::Group(_)));
    match specs
      .iter_mut()
      .find(|spec| spec.factors == factors && spec.keep == keep)
    {
      Some(spec) => match spec.ranges.last_mut() {
        Some(last) if last.1 == start => last.1 = end,
        _ => spec.ranges.push((start, end)),
      },
      None => specs.push(GroupSpec {
        ranges: vec![(start, end)],
        factors,
        keep,
      }),
    }
  }
  specs
}

/// Number of sites of each canonical state of the sequence in the ranges, without the listed sites
pub(crate) fn count_states(
  alphabet: &Alphabet,
  sequence: &Seq,
  ranges: &[(usize, usize)],
  listed: &[usize],
) -> SmallVec<[usize; INLINE_STATES]> {
  let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
  let mut counts: SmallVec<[usize; INLINE_STATES]> = smallvec![0; canonical.len()];
  for &(start, end) in ranges {
    let first_listed = listed.partition_point(|&pos| pos < start);
    let mut listed = listed[first_listed..]
      .iter()
      .copied()
      .take_while(|&pos| pos < end)
      .peekable();
    for pos in start..end {
      if listed.next_if_eq(&pos).is_some() {
        continue;
      }
      if let Some(index) = canonical.iter().position(|&state| state == sequence[pos]) {
        counts[index] += 1;
      }
    }
  }
  counts
}

struct SiteScaleBuilder<'a> {
  inputs: ScaleInputs<'a>,
  groups: SmallVec<[(AsciiChar, f64); INLINE_STATES]>,
  sites: Vec<(usize, f64)>,
}

impl<'a> SiteScaleBuilder<'a> {
  fn new(
    inputs: ScaleInputs<'a>,
    messages: &[&SparseSeqDistribution],
    canonical: &[AsciiChar],
    shared: &[SharedProfile],
    capacity: usize,
  ) -> Self {
    let groups = izip!(canonical, shared)
      .map(|(&state, profile)| {
        let children: f64 = messages.iter().map(|msg| msg.scales.group(state)).sum();
        (state, children + profile.log_norm)
      })
      .collect();
    Self {
      inputs,
      groups,
      sites: Vec::with_capacity(capacity),
    }
  }

  fn push(
    &mut self,
    messages: &[&SparseSeqDistribution],
    alphabet: &Alphabet,
    pos: usize,
    log_norm: f64,
    child_variable: &[bool],
    own_variable: bool,
  ) {
    let child_scales: f64 = izip!(messages, self.inputs.child_sequences, child_variable)
      .map(|(msg, child_sequence, &variable)| {
        let state = child_sequence[pos];
        if variable || !alphabet.is_canonical(state) {
          0.0
        } else {
          msg.scales.group(state)
        }
      })
      .sum();
    let state = self.inputs.sequence[pos];
    let base = if own_variable || !alphabet.is_canonical(state) {
      0.0
    } else {
      self.group(state)
    };
    self.sites.push((pos, log_norm + child_scales - base));
  }

  fn group(&self, state: AsciiChar) -> f64 {
    self
      .groups
      .iter()
      .find(|(group_state, _)| *group_state == state)
      .map_or(0.0, |(_, scale)| *scale)
  }

  fn finish(self) -> SiteScales {
    SiteScales::new(self.groups, self.sites)
  }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct ScaleInputs<'a> {
  pub(crate) sequence: &'a Seq,
  pub(crate) child_sequences: &'a [&'a Seq],
}

pub(crate) fn propagate_raw(exp_qt: &Array2<f64>, seq_dis: &SparseSeqDistribution) -> SparseSeqDistribution {
  let n_states = exp_qt.nrows();
  let mut message = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(seq_dis.variable.len()),
    fixed: FixedProfiles::default(),
    log_lh: seq_dis.log_lh,
    scales: seq_dis.scales.groups_only(),
    partial: seq_dis
      .partial
      .iter()
      .map(|group| PartialGroup {
        ranges: group.ranges.clone(),
        fixed: group.fixed.map_dis(|dis| propagate_site(exp_qt, dis)),
      })
      .collect(),
  };
  for (pos, var) in &seq_dis.variable {
    message
      .variable
      .insert_with(*pos, var.state, n_states, |row| propagate_into(exp_qt, var.dis, row));
  }

  for fixed in seq_dis.fixed.iter() {
    message
      .fixed
      .insert(fixed.state, fixed.count, propagate_site(exp_qt, &fixed.dis));
  }

  message
}

pub(crate) fn divide_out_site(profile: &[f64], message: &[f64]) -> SiteProfile {
  izip!(profile, message)
    .map(|(&value, &divisor)| divide_out_value(value, divisor))
    .collect()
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

fn is_close_profile(dis: &[f64], shared: &[f64]) -> bool {
  izip!(dis, shared)
    .all(|(&a, &b)| ((a.max(0.0) + FOLD_FLOOR) / (b.max(0.0) + FOLD_FLOOR)).ln().abs() <= FOLD_RELATIVE_TOL)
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

struct SharedProfile {
  dis: SiteProfile,
  log_norm: f64,
}
