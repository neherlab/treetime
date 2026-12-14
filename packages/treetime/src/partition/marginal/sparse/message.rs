use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::normalize::divide_out_value;
use crate::partition::marginal::sparse::candidate_sites::CandidateSites;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::storage::sparse::{
  FixedProfiles, INLINE_STATES, PartialGroup, PartialGroups, SiteProfile, SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use eyre::Report;
use indexmap::IndexMap;
use itertools::{Itertools, izip};
use ndarray::linalg::general_mat_vec_mul;
use ndarray::{Array1, Array2, ArrayViewMut1, aview_mut1, aview1};
use smallvec::{SmallVec, smallvec};
use treetime_primitives::{AsciiChar, LogLh, Seq};
use treetime_utils::array::softmax_with_log_norm::softmax_with_log_norm_inplace;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;

const FOLD_RELATIVE_TOL: f64 = 1e-3;
const FOLD_ABSOLUTE_TOL: f64 = 1e-12;

pub(crate) fn combine_messages(
  composition: &Composition,
  messages: &[&SparseSeqDistribution],
  sites: &CandidateSites,
  alphabet: &Alphabet,
  gtr_weight: Option<&Array1<f64>>,
  groups: Option<GroupInputs<'_>>,
) -> Result<SparseSeqDistribution, Report> {
  let n_states = alphabet.n_canonical();
  let mut seq_dis = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(sites.len()),
    fixed: FixedProfiles::default(),
    log_lh: messages.iter().map(|m| m.log_lh).sum(),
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

  let evaluated = sites.iter().map(|(pos, _, _)| pos).collect::<Vec<_>>();
  let mut kept = Vec::new();
  if let Some(GroupInputs { sequence, specs }) = groups {
    for spec in specs {
      let counts = sequence.count_states(alphabet, &spec.ranges, &evaluated);
      let profiles = canonical
        .iter()
        .map(|&state| {
          let mut dis = initial_log.clone();
          for (message, factor) in spec.factors_of(messages.len()).enumerate() {
            match factor {
              Factor::Missing => {},
              Factor::Default => add_log(&mut dis, log_fixed[message][state].dis.iter().copied()),
              Factor::Group(group) => add_log(&mut dis, log_partial[message][group][state].dis.iter().copied()),
            }
          }
          let log_norm = softmax_with_log_norm_inplace(aview_mut1(&mut dis));
          (dis, log_norm)
        })
        .collect_vec();
      let keep = spec.keep
        || izip!(&profiles, &shared, &counts)
          .any(|((dis, _), shared, &count)| count > 0 && !is_close_profile(dis, &shared.dis));
      for (index, (_, log_norm)) in profiles.iter().enumerate() {
        let count = counts[index];
        if count > 0 {
          seq_dis.log_lh += LogLh::new(count.to_f64_exact() * log_norm);
        }
        weights[index] -= count.to_f64_exact();
      }
      if keep {
        kept.push((spec.ranges.clone(), profiles));
      }
    }
  }
  let kept_at: PartialGroups = kept
    .iter()
    .map(|(ranges, _)| PartialGroup {
      ranges: ranges.clone(),
      fixed: FixedProfiles::default(),
    })
    .collect();

  for (pos, state, references) in sites.iter() {
    let mut log_vec = initial_log.clone();

    for (index, (msg, reference)) in izip!(messages, references).enumerate() {
      let log_fixed = log_fixed_at(index, pos);
      if let Some(var) = msg.variable.get(pos) {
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

    let is_shared = index.is_some_and(|index| {
      let applicable = kept_at
        .group_at(pos)
        .map_or(&shared[index].dis, |group| &kept[group].1[index].0);
      is_close_profile(&dis, applicable)
    });
    if !is_shared {
      let label = if let Some(index) = index {
        kept_counts[index] = kept_counts[index]
          .checked_sub(1)
          .ok_or_else(|| make_internal_report!("Candidates exceed composition for {state} at {pos}"))?;
        state
      } else {
        alphabet.char(most_likely_state(&aview1(&dis)).unwrap_or(0))
      };
      seq_dis.variable.insert(pos, label, &dis);
    }
  }

  if let Some(GroupInputs { sequence, .. }) = groups {
    let listed = seq_dis.variable.keys().copied().collect::<Vec<_>>();
    for (ranges, profiles) in kept {
      let stored = sequence.count_states(alphabet, &ranges, &listed);
      let mut fixed = FixedProfiles::default();
      for (index, (&state, (dis, _))) in izip!(&canonical, profiles).enumerate() {
        kept_counts[index] = kept_counts[index]
          .checked_sub(stored[index])
          .ok_or_else(|| make_internal_report!("Partial groups exceed composition for {state}"))?;
        fixed.insert(state, stored[index], dis);
      }
      seq_dis.partial.push(PartialGroup { ranges, fixed });
    }
  }

  for (index, (&state, SharedProfile { dis, log_norm })) in izip!(&canonical, shared).enumerate() {
    if weights[index] < 0.0 {
      return Err(make_internal_report!(
        "Listed and grouped sites exceed composition for {state}"
      ));
    }
    if weights[index] > 0.0 {
      seq_dis.log_lh += LogLh::new(weights[index] * log_norm);
    }
    seq_dis.fixed.insert(state, kept_counts[index], dis);
  }
  Ok(seq_dis)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Factor {
  Missing,
  Default,
  Group(usize),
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

#[derive(Clone, Copy)]
pub(crate) struct GroupInputs<'a> {
  pub(crate) sequence: &'a dyn NodeSeq,
  pub(crate) specs: &'a [GroupSpec],
}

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
  let mut specs: IndexMap<(Vec<(usize, Factor)>, bool), Vec<(usize, usize)>> = IndexMap::new();
  for (&start, &end) in bounds.iter().tuple_windows() {
    if range_contains(exclude, start) {
      continue;
    }
    let factors = izip!(messages, missing)
      .enumerate()
      .filter_map(|(index, (message, missing))| {
        if range_contains(missing, start) {
          Some((index, Factor::Missing))
        } else {
          message.group_at(start).map(|group| (index, Factor::Group(group)))
        }
      })
      .collect_vec();
    if factors.is_empty() {
      continue;
    }
    let keep = factors
      .iter()
      .any(|&(index, factor)| keep_groups_of[index] && matches!(factor, Factor::Group(_)));
    let ranges = specs.entry((factors, keep)).or_default();
    match ranges.last_mut() {
      Some(last) if last.1 == start => last.1 = end,
      _ => ranges.push((start, end)),
    }
  }
  specs
    .into_iter()
    .map(|((factors, keep), ranges)| GroupSpec { ranges, factors, keep })
    .collect()
}

pub(crate) fn count_states(
  alphabet: &Alphabet,
  sequence: &Seq,
  ranges: &[(usize, usize)],
  listed: &[usize],
) -> SmallVec<[usize; INLINE_STATES]> {
  let mut counts: SmallVec<[usize; INLINE_STATES]> = smallvec![0; alphabet.n_canonical()];
  add_state_counts(alphabet, &mut counts, ranges, listed, |pos| sequence[pos]);
  counts
}

pub(crate) fn add_state_counts(
  alphabet: &Alphabet,
  counts: &mut [usize],
  ranges: &[(usize, usize)],
  listed: &[usize],
  state_at: impl Fn(usize) -> AsciiChar,
) {
  let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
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
      if let Some(index) = canonical.iter().position(|&state| state == state_at(pos)) {
        counts[index] += 1;
      }
    }
  }
}

pub(crate) fn propagate_raw(exp_qt: &Array2<f64>, seq_dis: &SparseSeqDistribution) -> SparseSeqDistribution {
  let n_states = exp_qt.nrows();
  let mut message = SparseSeqDistribution {
    variable: VarPosMap::with_capacity(seq_dis.variable.len()),
    fixed: FixedProfiles::default(),
    log_lh: seq_dis.log_lh,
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
  izip!(dis, shared).all(|(&a, &b)| {
    (a == 0.0 && b == 0.0) || ((a - b).abs() <= FOLD_ABSOLUTE_TOL && (a / b).ln().abs() <= FOLD_RELATIVE_TOL)
  })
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
