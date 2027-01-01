use crate::homoplasy::site_branches::SiteBranches;
use crate::make_internal_report;
use crate::partition::resolve::{PartitionLayout, PartitionOrigin, PartitionPlan, partition_full_name};
use eyre::Report;
use itertools::Itertools;
use smart_default::SmartDefault;
use statrs::function::beta::beta_reg;
use statrs::function::gamma::gamma_lr;
use std::collections::BTreeSet;
use treetime_utils::cast::{ToF64Exact, f64_to_usize_saturating};

pub const HYPERVARIABLE_PARTITION_NAME: &str = "hypervariable";
pub const DEFAULT_BULK_TRIM_FRACTION: f64 = 0.98;
pub const DEFAULT_BONFERRONI_ALPHA: f64 = 1.0;
pub const DEFAULT_MIN_HITS: usize = 3;
pub const DEFAULT_MIN_RATE_MULTIPLE: f64 = 3.0;
pub const DEFAULT_MIN_PARTITION_SITES: usize = 10;

/// Settings for empirical within-partition hypervariable site discovery.
#[derive(Clone, Debug, PartialEq, SmartDefault)]
pub struct HypervariableParams {
  /// Fraction of lowest-hit sites within each base partition used to fit the bulk background
  /// distribution (trimmed upper tail excludes candidate outliers from biasing moments).
  #[default = 0.98]
  pub bulk_trim_fraction: f64,
  /// Genome-wide Bonferroni significance numerator (`p_threshold = bonferroni_alpha / total_sites`).
  #[default = 1.0]
  pub bonferroni_alpha: f64,
  /// Minimum number of branch hits required before a site can be classified as hypervariable.
  #[default = 3]
  pub min_hits: usize,
  /// Minimum multiple of the partition's bulk mean hits required for a hypervariable site.
  #[default = 3.0]
  pub min_rate_multiple: f64,
  /// Minimum number of sites in a base partition before outlier calling is attempted.
  #[default = 10]
  pub min_partition_sites: usize,
}

impl HypervariableParams {
  pub fn validate(&self) -> Result<(), Report> {
    if !self.bulk_trim_fraction.is_finite() || self.bulk_trim_fraction <= 0.5 || self.bulk_trim_fraction > 1.0 {
      return Err(make_internal_report!(
        "bulk_trim_fraction ({}) must be finite and in (0.5, 1.0]",
        self.bulk_trim_fraction
      ));
    }
    if !self.bonferroni_alpha.is_finite() || self.bonferroni_alpha <= 0.0 {
      return Err(make_internal_report!(
        "bonferroni_alpha ({}) must be finite and positive",
        self.bonferroni_alpha
      ));
    }
    if !self.min_rate_multiple.is_finite() || self.min_rate_multiple < 1.0 {
      return Err(make_internal_report!(
        "min_rate_multiple ({}) must be finite and at least 1.0",
        self.min_rate_multiple
      ));
    }
    Ok(())
  }
}

/// Result of refining base partition plans with an empirical hypervariable partition.
#[derive(Clone, Debug, PartialEq)]
pub struct HypervariableDiscovery {
  /// Refined disjoint partition plans covering the exact same sites as the base plans.
  pub plans: Vec<PartitionPlan>,
  /// Sorted 0-based alignment columns moved into the hypervariable partition.
  pub hypervariable_columns: Vec<usize>,
  /// 0-based index of the hypervariable partition in `plans`, or `None` if no sites were selected.
  pub hypervariable_partition_index: Option<usize>,
  /// Per-base-partition hit cutoffs (in the order of `base_plans`), `None` if skipped or no cutoff.
  pub per_partition_cutoffs: Vec<Option<usize>>,
}

/// Converts sparse per-site branch hit counts from `homoplasy::site_branches::sites_by_branch_count`
/// into a dense `0..alignment_length` hit-count vector suitable for `refine_plans_with_hypervariable`.
pub fn site_hits_from_branches(
  alignment_length: usize,
  site_branches: &[SiteBranches],
) -> Result<Vec<usize>, Report> {
  let mut hits = vec![0_usize; alignment_length];
  for entry in site_branches {
    let Some(slot) = hits.get_mut(entry.position) else {
      return Err(make_internal_report!(
        "SiteBranches position {} exceeds alignment length {alignment_length}",
        entry.position
      ));
    };
    *slot = entry.branches;
  }
  Ok(hits)
}

/// Carves within-partition hypervariable outlier sites out of `base_plans` for `alignment` into a
/// new disjoint `PartitionPlan`.
///
/// Each base partition belonging to `alignment` must use a compatible inferred nucleotide model
/// (so pooling sites across partitions cannot silently alter fixed model assignments). When
/// `observed` is `Some(mask)`, entirely unobserved columns (`mask[col] == false`) remain in their
/// base partitions (preserving total column coverage and the original `alignment_length`
/// Bonferroni denominator) but are excluded from background moment fitting and outlier selection.
///
/// Base partitions are never emptied; if no outlier sites are found, the original `base_plans` are
/// returned unchanged with `hypervariable_partition_index: None`.
pub fn refine_plans_with_hypervariable(
  base_plans: &[PartitionPlan],
  alignment: usize,
  alignment_length: usize,
  site_hits: &[usize],
  observed: Option<&[bool]>,
  params: &HypervariableParams,
) -> Result<HypervariableDiscovery, Report> {
  params.validate()?;
  if site_hits.len() != alignment_length {
    return Err(make_internal_report!(
      "site_hits length {} does not match alignment length {alignment_length}",
      site_hits.len()
    ));
  }
  if let Some(mask) = observed
    && mask.len() != alignment_length
  {
    return Err(make_internal_report!(
      "observed column mask length {} does not match alignment length {alignment_length}",
      mask.len()
    ));
  }
  if base_plans.is_empty() {
    return Err(make_internal_report!("base_plans cannot be empty"));
  }

  let mut seen_cols = vec![false; alignment_length];
  let mut total_alignment_sites = 0_usize;
  let mut first_target_plan: Option<&PartitionPlan> = None;
  let mut used_names = BTreeSet::new();

  for plan in base_plans {
    if let Some(name) = &plan.layout.name {
      used_names.insert(name.clone());
    }
    if plan.layout.alignment != alignment {
      continue;
    }
    if !plan.model.is_infer() {
      return Err(make_internal_report!(
        "Hypervariable partition discovery requires inferred nucleotide models, but {} uses fixed model {}",
        plan.layout.label(),
        plan.model.name()
      ));
    }
    if let Some(first) = first_target_plan {
      if plan.model != first.model {
        return Err(make_internal_report!(
          "Hypervariable partition discovery requires compatible models across partitions of alignment {alignment}, \
           but {} and {} differ",
          first.layout.label(),
          plan.layout.label()
        ));
      }
    } else {
      first_target_plan = Some(plan);
    }
    for &col in &plan.layout.columns {
      let Some(seen) = seen_cols.get_mut(col) else {
        return Err(make_internal_report!(
          "Partition {} references column {col}, outside alignment length {alignment_length}",
          plan.layout.label()
        ));
      };
      if *seen {
        return Err(make_internal_report!(
          "Column {col} appears in multiple base partitions of alignment {alignment}"
        ));
      }
      *seen = true;
      total_alignment_sites += 1;
    }
  }

  let Some(template_plan) = first_target_plan else {
    return Err(make_internal_report!(
      "No base partition belongs to alignment {alignment}"
    ));
  };
  if total_alignment_sites != alignment_length {
    return Err(make_internal_report!(
      "Base partitions of alignment {alignment} cover {total_alignment_sites} columns, expected {alignment_length}"
    ));
  }

  if total_alignment_sites == 0 {
    return Ok(HypervariableDiscovery {
      plans: base_plans.to_vec(),
      hypervariable_columns: vec![],
      hypervariable_partition_index: None,
      per_partition_cutoffs: vec![None; base_plans.len()],
    });
  }

  let p_threshold = params.bonferroni_alpha / total_alignment_sites.to_f64_exact();
  let mut per_partition_cutoffs = Vec::with_capacity(base_plans.len());
  let mut selected_set = BTreeSet::new();

  for plan in base_plans {
    if plan.layout.alignment != alignment {
      per_partition_cutoffs.push(None);
      continue;
    }
    let cols = &plan.layout.columns;
    let total_part_cols = cols.len();
    let mut sites: Vec<(usize, usize)> = cols
      .iter()
      .copied()
      .filter(|&col| observed.is_none_or(|mask| mask[col]))
      .map(|col| (site_hits[col], col))
      .collect();
    let n = sites.len();
    if n < params.min_partition_sites || n < 2 {
      per_partition_cutoffs.push(None);
      continue;
    }

    sites.sort_unstable();
    let max_hits = sites.last().map_or(0, |&(h, _)| h);
    if max_hits < params.min_hits {
      per_partition_cutoffs.push(None);
      continue;
    }

    let trim_n = f64_to_usize_saturating((n.to_f64_exact() * params.bulk_trim_fraction).floor()).clamp(1, n);
    let (bulk_mean, bulk_var) = hits_mean_and_var(&sites[..trim_n]);
    let (mean, var) = if bulk_mean > 0.0 {
      (bulk_mean, bulk_var)
    } else {
      // When >= bulk_trim_fraction of sites have 0 hits, fall back to the untrimmed mean under a
      // Poisson null so rare high-hit artifacts remain detectable in low-diversity alignments.
      let (full_mean, _) = hits_mean_and_var(&sites);
      (full_mean, full_mean)
    };
    if mean <= 0.0 {
      per_partition_cutoffs.push(None);
      continue;
    }

    let rate_floor = f64_to_usize_saturating((params.min_rate_multiple * mean).ceil());
    let min_k = params.min_hits.max(rate_floor);
    let Some(cutoff) = negbin_or_poisson_upper_cutoff(mean, var, p_threshold, min_k, max_hits) else {
      per_partition_cutoffs.push(None);
      continue;
    };

    let part_selected: Vec<usize> = sites
      .iter()
      .rev()
      .take_while(|&&(hits, _)| hits >= cutoff)
      .map(|&(_, col)| col)
      .collect();

    // Never empty a base partition: if every site hits the cutoff, none is an outlier relative to it.
    if part_selected.is_empty() || part_selected.len() >= total_part_cols {
      per_partition_cutoffs.push(None);
      continue;
    }

    per_partition_cutoffs.push(Some(cutoff));
    selected_set.extend(part_selected);
  }

  if selected_set.is_empty() {
    return Ok(HypervariableDiscovery {
      plans: base_plans.to_vec(),
      hypervariable_columns: vec![],
      hypervariable_partition_index: None,
      per_partition_cutoffs,
    });
  }

  let hypervariable_columns: Vec<usize> = selected_set.iter().copied().collect();
  let n_alignments = base_plans.iter().map(|p| p.layout.alignment).unique().count();
  let alignment_label = template_plan.layout.alignment_label();

  let (bare_name, full_name) = unique_hypervariable_name(&alignment_label.label(), n_alignments, &used_names);

  let mut plans: Vec<PartitionPlan> = base_plans
    .iter()
    .map(|plan| {
      if plan.layout.alignment != alignment {
        return plan.clone();
      }
      let mut updated = plan.clone();
      updated.layout.columns.retain(|col| !selected_set.contains(col));
      updated
    })
    .collect();

  let hyper_plan = PartitionPlan {
    layout: PartitionLayout {
      number: plans.len() + 1,
      name: Some(full_name.clone()),
      alignment,
      columns: hypervariable_columns.clone(),
      origin: PartitionOrigin {
        alignment_name: alignment_label.name,
        bare_name: Some(bare_name),
        rule: None,
        codon_positions: None,
        cds: vec![],
        peptides: vec![],
      },
    },
    model: template_plan.model.clone(),
  };
  plans.push(hyper_plan);

  // Order the refined alignment's partitions by their first column to match `resolve_rules` on
  // `RuleSelection::Sites`, so integrated runs and frozen-layout replays assign identical partition
  // indices and floating-point accumulation order.
  let mut aligned: Vec<PartitionPlan> = plans
    .iter()
    .filter(|plan| plan.layout.alignment == alignment)
    .cloned()
    .collect();
  aligned.sort_by_key(|plan| plan.layout.columns.first().copied().unwrap_or(usize::MAX));
  let mut aligned_iter = aligned.into_iter();
  for plan in &mut plans {
    if plan.layout.alignment == alignment
      && let Some(sorted_plan) = aligned_iter.next()
    {
      *plan = sorted_plan;
    }
  }

  let mut hyper_index = None;
  for (idx, plan) in plans.iter_mut().enumerate() {
    plan.layout.number = idx + 1;
    if plan.layout.alignment == alignment && plan.layout.name.as_deref() == Some(full_name.as_str()) {
      hyper_index = Some(idx);
    }
  }

  Ok(HypervariableDiscovery {
    plans,
    hypervariable_columns,
    hypervariable_partition_index: hyper_index,
    per_partition_cutoffs,
  })
}

fn unique_hypervariable_name(
  alignment_label: &str,
  n_alignments: usize,
  used_names: &BTreeSet<String>,
) -> (String, String) {
  let collides = |candidate: &str| used_names.iter().any(|used| used.eq_ignore_ascii_case(candidate));
  let bare = HYPERVARIABLE_PARTITION_NAME.to_owned();
  let full = partition_full_name(alignment_label, Some(&bare), n_alignments);
  if !collides(&full) {
    return (bare, full);
  }
  for suffix in 2_usize.. {
    let bare = format!("{HYPERVARIABLE_PARTITION_NAME}_{suffix}");
    let full = partition_full_name(alignment_label, Some(&bare), n_alignments);
    if !collides(&full) {
      return (bare, full);
    }
  }
  unreachable!("usize suffix space is effectively unbounded")
}

fn hits_mean_and_var(sites: &[(usize, usize)]) -> (f64, f64) {
  let n = sites.len();
  if n == 0 {
    return (0.0, 0.0);
  }
  let nf = n.to_f64_exact();
  let mean = sites.iter().map(|&(h, _)| h.to_f64_exact()).sum::<f64>() / nf;
  let sum_sq: f64 = sites
    .iter()
    .map(|&(h, _)| {
      let diff = h.to_f64_exact() - mean;
      diff * diff
    })
    .sum();
  (mean, sum_sq / nf)
}

/// Exact upper-tail survival probability `P(X >= k)` for:
/// - `X ~ NegativeBinomial(r, p)` when `var > mean`, where `r = mean^2 / (var - mean)`,
///   `p = r / (r + mean)`, `q = 1 - p = mean / (r + mean)`, using the exact regularized incomplete
///   beta identity `P(X >= k) = I_q(k, r)`.
/// - `X ~ Poisson(mean)` when `var <= mean`, using the exact regularized lower incomplete gamma
///   identity `P(X >= k) = P(k, mean)`.
pub fn negbin_or_poisson_survival(k: usize, mean: f64, var: f64) -> f64 {
  if k == 0 {
    return 1.0;
  }
  if !mean.is_finite() || mean <= 0.0 {
    return 0.0;
  }
  let kf = k.to_f64_exact();
  let survival = if var.is_finite() && var > mean + 1e-12 * mean {
    let r = mean.powi(2) / (var - mean);
    let q = mean / (r + mean);
    if !r.is_finite() || !q.is_finite() || r <= 0.0 || q <= 0.0 {
      gamma_lr(kf, mean)
    } else if q >= 1.0 {
      1.0
    } else {
      beta_reg(kf, r, q)
    }
  } else {
    gamma_lr(kf, mean)
  };
  if survival.is_nan() {
    0.0
  } else {
    survival.clamp(0.0, 1.0)
  }
}

/// Finds the smallest integer `k` in `min_k..=max_hits` such that
/// `negbin_or_poisson_survival(k, mean, var) < p_threshold`.
///
/// Uses binary search over `min_k..=max_hits` since `P(X >= k)` is strictly decreasing in `k`.
pub fn negbin_or_poisson_upper_cutoff(
  mean: f64,
  var: f64,
  p_threshold: f64,
  min_k: usize,
  max_hits: usize,
) -> Option<usize> {
  if min_k > max_hits || !mean.is_finite() || mean <= 0.0 || !p_threshold.is_finite() || p_threshold <= 0.0 {
    return None;
  }
  if negbin_or_poisson_survival(max_hits, mean, var) >= p_threshold {
    return None;
  }
  let mut lo = min_k;
  let mut hi = max_hits;
  while lo < hi {
    let mid = lo + (hi - lo).div_euclid(2);
    if negbin_or_poisson_survival(mid, mean, var) < p_threshold {
      hi = mid;
    } else {
      lo = mid + 1;
    }
  }
  Some(lo)
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::gtr::get_gtr::{GtrModel, JC69Params};
  use statrs::function::gamma::ln_gamma;

  fn direct_poisson_survival(k: usize, mean: f64) -> f64 {
    let mut cdf = 0.0;
    for j in 0..k {
      let jf = j.to_f64_exact();
      let log_pmf = jf * mean.ln() - mean - ln_gamma(jf + 1.0);
      cdf += log_pmf.exp();
    }
    (1.0 - cdf).clamp(0.0, 1.0)
  }

  fn direct_negbin_survival(k: usize, mean: f64, var: f64) -> f64 {
    let r = mean.powi(2) / (var - mean);
    let p = r / (r + mean);
    let q = mean / (r + mean);
    let mut cdf = 0.0;
    for j in 0..k {
      let jf = j.to_f64_exact();
      let log_pmf = ln_gamma(r + jf) - ln_gamma(r) - ln_gamma(jf + 1.0) + r * p.ln() + jf * q.ln();
      cdf += log_pmf.exp();
    }
    (1.0 - cdf).clamp(0.0, 1.0)
  }

  fn whole_plan(length: usize) -> Vec<PartitionPlan> {
    vec![PartitionPlan {
      layout: PartitionLayout::whole(1, length),
      model: GtrModel::default(),
    }]
  }

  #[test]
  fn survival_matches_direct_pmf_for_poisson_and_negbin() {
    for &mean in &[0.1, 1.2, 5.0, 20.0] {
      for &k in &[0_usize, 1, 2, 5, 10, 25] {
        let got = negbin_or_poisson_survival(k, mean, mean);
        let expected = direct_poisson_survival(k, mean);
        assert!(
          (got - expected).abs() < 1e-11,
          "Poisson mismatch mean={mean} k={k}: got {got}, expected {expected}"
        );
      }
    }

    for &(mean, var) in &[(0.5, 1.5), (1.0, 4.0), (5.0, 25.0), (20.0, 120.0)] {
      for &k in &[0_usize, 1, 3, 8, 20, 50] {
        let got = negbin_or_poisson_survival(k, mean, var);
        let expected = direct_negbin_survival(k, mean, var);
        assert!(
          (got - expected).abs() < 1e-11,
          "NegBin mismatch mean={mean} var={var} k={k}: got {got}, expected {expected}"
        );
      }
    }
  }

  #[test]
  fn survival_handles_extreme_tail_without_truncation() {
    // High mean and strong overdispersion where a fixed 500-step cap would fail badly.
    let mean = 200.0;
    let var = 4000.0;
    let s_moderate = negbin_or_poisson_survival(300, mean, var);
    let s_extreme = negbin_or_poisson_survival(1200, mean, var);
    assert!(s_moderate > 0.01 && s_moderate < 0.25, "s_moderate={s_moderate}");
    assert!(s_extreme > 0.0 && s_extreme < 1e-8, "s_extreme={s_extreme}");

    let cutoff = negbin_or_poisson_upper_cutoff(mean, var, 1e-5, 3, 2000).expect("cutoff exists");
    assert!(negbin_or_poisson_survival(cutoff, mean, var) < 1e-5);
    assert!(negbin_or_poisson_survival(cutoff - 1, mean, var) >= 1e-5);
  }

  #[test]
  fn discovers_injected_outliers_and_preserves_disjoint_coverage() -> Result<(), Report> {
    let length = 1000;
    let mut hits = vec![0_usize; length];
    // Background: ~0.4 hits per site (mostly 0, 1, 2).
    for (i, slot) in hits.iter_mut().enumerate() {
      *slot = match i % 10 {
        0..=6 => 0,
        7 | 8 => 1,
        _ => 2,
      };
    }
    let injected = [17_usize, 142, 511, 808, 995];
    for &pos in &injected {
      hits[pos] = 15;
    }

    let base = vec![
      PartitionPlan {
        layout: PartitionLayout {
          number: 1,
          name: Some("cp1".to_owned()),
          alignment: 1,
          columns: (0..length).step_by(2).collect(),
          origin: PartitionOrigin::default(),
        },
        model: GtrModel::default(),
      },
      PartitionPlan {
        layout: PartitionLayout {
          number: 2,
          name: Some("cp2".to_owned()),
          alignment: 1,
          columns: (1..length).step_by(2).collect(),
          origin: PartitionOrigin::default(),
        },
        model: GtrModel::default(),
      },
    ];

    let discovery = refine_plans_with_hypervariable(&base, 1, length, &hits, None, &HypervariableParams::default())?;
    assert_eq!(discovery.hypervariable_columns, injected);
    assert_eq!(discovery.hypervariable_partition_index, Some(2));
    assert_eq!(discovery.plans.len(), 3);
    assert_eq!(discovery.plans[2].layout.name.as_deref(), Some("hypervariable"));

    // Verify exact disjointness and complete coverage.
    let mut covered = BTreeSet::new();
    for (idx, plan) in discovery.plans.iter().enumerate() {
      assert_eq!(plan.layout.number, idx + 1);
      assert!(!plan.layout.columns.is_empty());
      for &col in &plan.layout.columns {
        assert!(covered.insert(col), "duplicate column {col}");
      }
    }
    assert_eq!(covered.len(), length);
    Ok(())
  }

  #[test]
  fn selects_zero_sites_under_clean_null_and_via_site_branches() -> Result<(), Report> {
    let length = 500;
    let mut branches = Vec::new();
    for pos in 0..length {
      let count = match pos % 5 {
        0 | 1 => 0,
        2 | 3 => 1,
        _ => 2,
      };
      if count > 0 {
        branches.push(SiteBranches {
          position: pos,
          branches: count,
        });
      }
    }
    let hits = site_hits_from_branches(length, &branches)?;
    let base = whole_plan(length);
    let discovery = refine_plans_with_hypervariable(&base, 1, length, &hits, None, &HypervariableParams::default())?;
    assert!(discovery.hypervariable_columns.is_empty());
    assert_eq!(discovery.hypervariable_partition_index, None);
    assert_eq!(discovery.plans, base);
    Ok(())
  }

  #[test]
  fn disambiguates_existing_hypervariable_name_and_never_empties_partition() -> Result<(), Report> {
    let length = 200;
    let mut hits = vec![0_usize; length];
    hits[5] = 25;
    hits[10] = 30;
    let base = vec![PartitionPlan {
      layout: PartitionLayout {
        number: 1,
        name: Some("hypervariable".to_owned()),
        alignment: 1,
        columns: (0..length).collect(),
        origin: PartitionOrigin::default(),
      },
      model: GtrModel::default(),
    }];
    let discovery = refine_plans_with_hypervariable(&base, 1, length, &hits, None, &HypervariableParams::default())?;
    assert_eq!(discovery.hypervariable_columns, vec![5, 10]);
    assert_eq!(discovery.plans[1].layout.name.as_deref(), Some("hypervariable_2"));

    // All sites having identical high hits cannot empty the base partition.
    let all_high = vec![50_usize; 100];
    let whole = whole_plan(100);
    let none = refine_plans_with_hypervariable(&whole, 1, 100, &all_high, None, &HypervariableParams::default())?;
    assert!(none.hypervariable_columns.is_empty());
    assert_eq!(none.plans, whole);
    Ok(())
  }

  #[test]
  fn unobserved_columns_do_not_depress_background_and_fixed_models_are_rejected() -> Result<(), Report> {
    // 19 single-hit observed sites + 1 three-hit site + 80 completely unobserved columns.
    // Without the observed mask, the 80 zero-hit columns would make the 3-hit site look like a
    // statistically significant outlier; with the mask, it is properly retained in the base class.
    let length = 100;
    let mut hits = vec![0_usize; length];
    let mut observed = vec![false; length];
    for i in 0..19 {
      hits[i] = 1;
      observed[i] = true;
    }
    hits[19] = 3;
    observed[19] = true;

    let base = whole_plan(length);
    let with_mask =
      refine_plans_with_hypervariable(&base, 1, length, &hits, Some(&observed), &HypervariableParams::default())?;
    assert!(
      with_mask.hypervariable_columns.is_empty(),
      "unobserved columns must not push a 3-hit site above the bulk threshold"
    );

    // Fixed non-inferred models must be rejected explicitly rather than silently cloned.
    let fixed_base = vec![PartitionPlan {
      layout: PartitionLayout::whole(1, length),
      model: GtrModel::JC69(JC69Params::default()),
    }];
    let err = refine_plans_with_hypervariable(
      &fixed_base,
      1,
      length,
      &hits,
      Some(&observed),
      &HypervariableParams::default(),
    );
    assert!(err.is_err(), "expected fixed model to be rejected");
    Ok(())
  }
}
