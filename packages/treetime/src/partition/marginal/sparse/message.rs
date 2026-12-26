use super::counts::Counts;
use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::normalize::divide_out_value;
use crate::partition::marginal::sparse::candidate_sites::CandidateSites;
#[cfg(test)]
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
use std::collections::BTreeMap;
use treetime_primitives::{AsciiChar, LogLh};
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
  groups: impl IntoIterator<Item = Result<(GroupSpec, Counts), Report>>,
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
    .map(|msg| msg.fixed.map_dis(|profile| profile.iter().map(|&p| p.ln()).collect()))
    .collect();
  let shared: SmallVec<[SharedProfile; INLINE_STATES]> = canonical
    .iter()
    .map(|&state| {
      let mut dis = initial_log.clone();
      for log_fixed in &log_fixed {
        add_log(&mut dis, log_fixed[state].dis.iter().copied());
      }
      let log_product = dis.clone();
      let log_norm = softmax_with_log_norm_inplace(aview_mut1(&mut dis));
      SharedProfile {
        log_product,
        dis,
        log_norm,
      }
    })
    .collect();
  let log_partial: SmallVec<[Vec<FixedProfiles>; 2]> = messages
    .iter()
    .map(|msg| {
      msg
        .partial
        .iter()
        .map(|group| group.fixed.map_dis(|profile| profile.iter().map(|&p| p.ln()).collect()))
        .collect()
    })
    .collect();
  let log_fixed_at = |index: usize, pos: usize| -> &FixedProfiles {
    messages[index]
      .group_at(pos)
      .map_or(&log_fixed[index], |group| &log_partial[index][group])
  };

  let mut partial = Vec::new();
  for group in groups {
    let (spec, counts) = group?;
    let profiles = canonical
      .iter()
      .zip(&shared)
      .map(|(&state, base)| {
        let mut dis = if spec.factors.len() * 2 < messages.len() && base.log_product.iter().all(|x| x.is_finite()) {
          let mut dis = base.log_product.clone();
          for &(message, factor) in &spec.factors {
            for (v, d) in dis.iter_mut().zip(&log_fixed[message][state].dis) {
              *v -= d;
            }
            if let Factor::Group(group) = factor {
              add_log(&mut dis, log_partial[message][group][state].dis.iter().copied());
            }
          }
          dis
        } else {
          let mut dis = initial_log.clone();
          for (message, factor) in spec.factors_of(messages.len()).enumerate() {
            match factor {
              Factor::Missing => {},
              Factor::Default => add_log(&mut dis, log_fixed[message][state].dis.iter().copied()),
              Factor::Group(group) => add_log(&mut dis, log_partial[message][group][state].dis.iter().copied()),
            }
          }
          dis
        };
        let log_norm = softmax_with_log_norm_inplace(aview_mut1(&mut dis));
        (dis, log_norm)
      })
      .collect_vec();
    let keep = spec.force_keep
      || izip!(&profiles, &shared, &counts)
        .any(|((dis, _), shared, &count)| count > 0 && !is_close_profile(dis, &shared.dis));
    let mut fixed = FixedProfiles::default();
    for (index, (&state, (dis, log_norm))) in izip!(&canonical, profiles).enumerate() {
      let count = counts[index];
      if count > 0 {
        seq_dis.log_lh += LogLh::new(count.to_f64_exact() * log_norm);
      }
      weights[index] -= count.to_f64_exact();
      if keep {
        kept_counts[index] = kept_counts[index]
          .checked_sub(count)
          .ok_or_else(|| make_internal_report!("Partial groups exceed composition for {state}"))?;
        fixed.insert(state, count, dis);
      }
    }
    if keep {
      partial.push(PartialGroup {
        ranges: spec.ranges.into(),
        fixed,
      });
    }
  }
  seq_dis.partial = partial.into_iter().collect();

  for (pos, state, references) in sites.iter() {
    let mut log_vec = initial_log.clone();

    for (index, (msg, reference)) in izip!(messages, references).enumerate() {
      let log_fixed = log_fixed_at(index, pos);
      if let Some(var) = msg.variable.get(pos) {
        add_log(&mut log_vec, var.dis.iter().map(|&p| p.ln()));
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

    let label = if let Some(index) = index {
      let group = seq_dis.group_at(pos);
      if group.is_none() && is_close_profile(&dis, &shared[index].dis) {
        continue;
      }
      kept_counts[index] = kept_counts[index]
        .checked_sub(1)
        .ok_or_else(|| make_internal_report!("Candidates exceed composition for {state} at {pos}"))?;
      if let Some(group) = group
        && let Some(profile) = seq_dis.partial.fixed_mut(group, state)
        && is_close_profile(&dis, &profile.dis)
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

  for (index, (&state, SharedProfile { dis, log_norm, .. })) in izip!(&canonical, shared).enumerate() {
    if weights[index] < 0.0 {
      return Err(make_internal_report!("Shared sites exceed composition for {state}"));
    }
    if weights[index] > 0.0 {
      seq_dis.log_lh += LogLh::new(weights[index] * log_norm);
    }
    seq_dis.fixed.insert(state, kept_counts[index], dis);
  }
  Ok(seq_dis)
}

#[cfg(test)]
pub(super) fn counted_groups<'a>(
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
    let counts = sequence.count_states(alphabet, &spec.ranges, &listed);
    Ok((spec, counts))
  })
}

pub(crate) fn group_specs<'a>(
  messages: &'a [&'a SparseSeqDistribution],
  missing: &'a [&'a [(usize, usize)]],
  exclude: &'a [(usize, usize)],
) -> impl Iterator<Item = GroupSpec> + 'a {
  debug_assert_eq!(messages.len(), missing.len());
  let mut events = Vec::new();
  for (index, (message, ranges)) in izip!(messages, missing).enumerate() {
    for &(start, end) in ranges
      .iter()
      .chain(message.partial.iter().flat_map(|g| g.ranges.iter()))
    {
      events.extend([(start, index), (end, index)]);
    }
  }
  if !events.is_empty() {
    for &(start, end) in exclude {
      events.extend([(start, messages.len()), (end, messages.len())]);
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
      if index < messages.len() {
        if range_contains(missing[index], start) {
          active.insert(index, Factor::Missing);
        } else if let Some(group) = messages[index].group_at(start) {
          active.insert(index, Factor::Group(group));
        } else {
          active.remove(&index);
        }
      }
      let &(end, _) = events.peek()?;
      if start == end || active.is_empty() || range_contains(exclude, start) {
        continue;
      }
      return Some(GroupSpec {
        ranges: vec![(start, end)],
        factors: active.iter().map(|(&i, &f)| (i, f)).collect(),
        force_keep: false,
      });
    }
  });
  let mut grouped: IndexMap<_, Vec<(usize, usize)>> = IndexMap::new();
  for span in spans.by_ref() {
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
  grouped
    .into_iter()
    .map(|(factors, ranges)| GroupSpec {
      ranges,
      factors,
      force_keep: false,
    })
    .chain(spans)
}

#[derive(Clone, Debug)]
pub(crate) struct GroupSpec {
  pub(crate) ranges: Vec<(usize, usize)>,
  pub(crate) factors: Vec<(usize, Factor)>,
  /// Preserve this group even when its profile would fold into the default.
  pub(crate) force_keep: bool,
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
  propagate_inherited(exp_qt, seq_dis, &[])
}

/// Forward origin rows already hold π. Copy them exactly, independently of t.
/// The forward layout splits every group at changes of origin status.
pub(super) fn propagate_inherited(
  exp_qt: &Array2<f64>,
  seq_dis: &SparseSeqDistribution,
  origins: &[(usize, usize)],
) -> SparseSeqDistribution {
  let mut variable = VarPosMap::with_capacity(seq_dis.variable.len());
  for (pos, var) in &seq_dis.variable {
    if range_contains(origins, *pos) {
      variable.insert(*pos, var.state, var.dis);
    } else {
      variable.insert_with(*pos, var.state, exp_qt.nrows(), |row| {
        propagate_into(exp_qt, var.dis, row);
      });
    }
  }
  SparseSeqDistribution {
    variable,
    fixed: seq_dis.fixed.map_dis(|dis| propagate_site(exp_qt, dis)),
    log_lh: seq_dis.log_lh,
    partial: seq_dis.partial.map_fixed(|group| {
      if range_contains(origins, group.ranges[0].0) {
        group.fixed.clone()
      } else {
        group.fixed.map_dis(|dis| propagate_site(exp_qt, dis))
      }
    }),
  }
}

pub(crate) fn divide_out_site(profile: &[f64], message: &[f64]) -> SiteProfile {
  izip!(profile, message)
    .map(|(&value, &divisor)| divide_out_value(value, divisor))
    .collect()
}

pub(super) fn propagate_site(exp_qt: &Array2<f64>, profile: &[f64]) -> SiteProfile {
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

pub(super) fn is_close_profile(candidate: &[f64], shared: &[f64]) -> bool {
  izip!(candidate, shared).all(|(&a, &b)| {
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
  log_product: SiteProfile,
  dis: SiteProfile,
  log_norm: f64,
}
