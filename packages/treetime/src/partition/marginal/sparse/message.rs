use super::counts::Counts;
use super::layout::{Factor, GroupSpec, Layout};
use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::normalize::divide_out_value;
use crate::partition::storage::sparse::{
  FixedProfiles, INLINE_STATES, PartialGroup, PartialGroups, SiteProfile, SparseSeqDistribution,
};
use crate::partition::storage::var_pos_map::VarPosMap;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::linalg::general_mat_vec_mul;
use ndarray::{Array1, Array2, ArrayViewMut1, aview_mut1, aview1};
use smallvec::{SmallVec, smallvec};
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::array::softmax_with_log_norm::softmax_with_log_norm_inplace;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::{range_contains, range_position};

const FOLD_RELATIVE_TOL: f64 = 1e-3;
const FOLD_ABSOLUTE_TOL: f64 = 1e-12;

/// The layout owns likelihood multiplicities. Folding only transfers counts
/// into the output profile that will represent those positions in later passes.
pub(super) fn combine_messages(
  messages: &[&SparseSeqDistribution],
  alphabet: &Alphabet,
  gtr_weight: Option<&Array1<f64>>,
  layout: Layout<'_, impl Iterator<Item = Result<(GroupSpec, Counts), Report>>>,
) -> Result<SparseSeqDistribution, Report> {
  let sites = layout.sites;
  let products = Products::new(messages, alphabet, gtr_weight);
  let mut log_lh: LogLh = messages.iter().map(|m| m.log_lh).sum();
  let mut folded: Counts = smallvec![0; alphabet.n_canonical()];
  let mut partial = Vec::new();
  let defaults = layout.visit_groups(|spec, counts| {
    let profiles = alphabet
      .canonical()
      .zip(&products.shared)
      .map(|(state, base)| products.group(&spec, state, base))
      .collect_vec();
    let keep = spec.force_keep
      || izip!(&profiles, &products.shared, &counts)
        .any(|((dis, _), shared, &count)| count > 0 && !is_close_profile(dis, &shared.dis));
    let mut fixed = FixedProfiles::default();
    for (state, (dis, log_norm), count, extra) in izip!(alphabet.canonical(), profiles, counts, &mut folded) {
      if count > 0 {
        log_lh += LogLh::new(count.to_f64_exact() * log_norm);
      }
      if keep {
        fixed.insert(state, count, dis);
      } else {
        *extra += count;
      }
    }
    if keep {
      partial.push(PartialGroup {
        ranges: spec.ranges,
        fixed,
      });
    }
    Ok(())
  })?;

  let mut partial: PartialGroups = partial.into_iter().collect();
  let mut variable = VarPosMap::with_capacity(sites.len());
  for (pos, state, references) in sites.iter() {
    let (dis, log_norm) = products.site(alphabet, pos, state, references);
    log_lh += LogLh::new(log_norm);
    let label = if let Some(index) = alphabet.canonical().position(|c| c == state) {
      if let Some(group) = partial.group_at(pos) {
        if let Some(profile) = partial.fixed_mut(group, state)
          && is_close_profile(&dis, &profile.dis)
        {
          profile.count += 1;
          continue;
        }
      } else if is_close_profile(&dis, &products.shared[index].dis) {
        folded[index] += 1;
        continue;
      }
      state
    } else {
      alphabet.char(most_likely_state(&aview1(&dis)).unwrap_or(0))
    };
    variable.insert(pos, label, &dis);
  }
  let mut fixed = FixedProfiles::default();
  for (state, base, count, extra) in izip!(alphabet.canonical(), products.shared, defaults, folded) {
    if count > 0 {
      log_lh += LogLh::new(count.to_f64_exact() * base.log_norm);
    }
    fixed.insert(state, count + extra, base.dis);
  }
  Ok(SparseSeqDistribution {
    variable,
    fixed,
    log_lh,
    partial,
  })
}

/// Log-space factors and default products shared by all rows of a combination.
/// Each calculation returns its normalized profile and its own log scale.
struct Products<'a> {
  messages: &'a [&'a SparseSeqDistribution],
  initial_log: SiteProfile,
  log_fixed: SmallVec<[FixedProfiles; 2]>,
  log_partial: SmallVec<[Vec<FixedProfiles>; 2]>,
  shared: SmallVec<[SharedProfile; INLINE_STATES]>,
}

impl<'a> Products<'a> {
  fn new(messages: &'a [&'a SparseSeqDistribution], alphabet: &Alphabet, gtr_weight: Option<&Array1<f64>>) -> Self {
    let initial_log: SiteProfile = gtr_weight.map_or_else(
      || smallvec![0.0; alphabet.n_canonical()],
      |w| w.iter().map(|p| p.ln()).collect(),
    );
    let log_fixed: SmallVec<[FixedProfiles; 2]> = messages
      .iter()
      .map(|msg| msg.fixed.map_dis(|profile| profile.iter().map(|&p| p.ln()).collect()))
      .collect();
    let shared = alphabet
      .canonical()
      .map(|state| {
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

    Self {
      messages,
      initial_log,
      log_fixed,
      log_partial,
      shared,
    }
  }

  fn group(&self, spec: &GroupSpec, state: AsciiChar, base: &SharedProfile) -> (SiteProfile, f64) {
    let mut dis = if spec.factors.len() * 2 < self.messages.len() && base.log_product.iter().all(|x| x.is_finite()) {
      let mut dis = base.log_product.clone();
      for &(message, factor) in &spec.factors {
        for (v, d) in dis.iter_mut().zip(&self.log_fixed[message][state].dis) {
          *v -= d;
        }
        if let Factor::Group(group) = factor {
          add_log(&mut dis, self.log_partial[message][group][state].dis.iter().copied());
        }
      }
      dis
    } else {
      let mut dis = self.initial_log.clone();
      for (message, factor) in spec.factors_of(self.messages.len()).enumerate() {
        match factor {
          Factor::Missing => {},
          Factor::Default => add_log(&mut dis, self.log_fixed[message][state].dis.iter().copied()),
          Factor::Group(group) => add_log(&mut dis, self.log_partial[message][group][state].dis.iter().copied()),
        }
      }
      dis
    };
    let log_norm = softmax_with_log_norm_inplace(aview_mut1(&mut dis));
    (dis, log_norm)
  }

  fn site(
    &self,
    alphabet: &Alphabet,
    pos: usize,
    state: AsciiChar,
    references: &[Option<AsciiChar>],
  ) -> (SiteProfile, f64) {
    let mut log_vec = self.initial_log.clone();

    for (index, (msg, reference)) in izip!(self.messages, references).enumerate() {
      let log_fixed = msg
        .group_at(pos)
        .map_or(&self.log_fixed[index], |group| &self.log_partial[index][group]);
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
    (log_vec, log_norm)
  }
}

/// Downward origins already hold π. Upward their scalar is integrated
/// locally, but division still needs the explicit keys and group indices.
/// A subtree group may span both inherited sites and independent origins.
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
      if !origins.is_empty()
        && group
          .ranges
          .iter()
          .all(|&(lo, hi)| range_position(origins, lo, |&r| r).is_some_and(|i| hi <= origins[i].1))
      {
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
