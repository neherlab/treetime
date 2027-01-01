use crate::alphabet::alphabet::Alphabet;
use crate::build::counts::{ColumnAssignment, MatMutationStats};
use crate::build::mat::Mat;
use crate::gtr::gtr::Mu;
use crate::gtr::infer_gtr::common::{GtrSharing, InferGtrOptions, InferGtrResult, MutationCounts, infer_gtr_group};
use crate::make_internal_report;
use crate::progress::LogSink;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::Itertools;
use ndarray::{Array1, Array2};
use treetime_primitives::{AsciiChar, AsciiTable, StateSet};
use treetime_utils::cast::{ToF64Exact, f64_to_usize_saturating};

/// Fixed-point quantization factor: 1024 integer units per nat of log-likelihood.
const SCORE_SCALE: f64 = 1024.0;
/// Pseudo-count for genome-wide directed substitution rates.
const GLOBAL_PSEUDOCOUNT: f64 = 1.0;
/// Gamma-Poisson empirical Bayes shrinkage pseudo-hits pulling partition shapes toward the
/// genome-wide directed shape scaled by each partition's empirical relative rate.
const PARTITION_SHAPE_SHRINKAGE: f64 = 5.0;
/// Maximum tabulated edge mutation count before switching to the concave linear tail continuation.
const MAX_BRANCH_TABLE: usize = 4096;

/// Rate estimation strategy used to compile `ProfiledCosts`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RateModel {
  /// Empirical directed rates `q^{(g)}_{from -> to}` with shrinkage toward the genome-wide shape.
  Directed,
  /// Reversible GTR rates `Q^{(g)}_{from -> to} = mu_g * pi^{(g)}_to * W^{(g)}_{to, from}` fitted
  /// by reusing `gtr::infer_gtr::common::infer_gtr_group`.
  ReversibleGtr { sharing: GtrSharing },
}

/// Immutable integer substitution-rate and concave branch-length cost table shared across native
/// placement, SPR, local rebuilds, and refresh verification.
///
/// For any edge `e` with `m` substitutions `{s_1, ..., s_m}`, the quantized profile negative
/// log-likelihood score is:
///
/// `edge_cost(e) = branch_cost(m) + sum_{i=1..m} sub_penalty(s_i)`
///
/// where `sub_penalty(s) = round(SCORE_SCALE * (ln(Q_max) - ln(Q^{(g)}_{from -> to}))) >= 0`
/// and `branch_cost(m)` is a discretely concave, monotonically non-decreasing quantization of
/// `f(m) - m * ln(Q_max)` with `f(m) = -(m ln(m/L) + (L - m) ln(1 - m/L))`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ProfiledCosts {
  uniform: bool,
  n_states: usize,
  n_partitions: usize,
  canonical: Vec<AsciiChar>,
  char_index: AsciiTable<u8>,
  /// Partition index `0..n_partitions` per alignment site (`empty` when `n_partitions == 1`).
  site_partition: Vec<usize>,
  /// Flattened `n_partitions * n_states * n_states` non-negative substitution penalties.
  penalties: Vec<u32>,
  /// Index of the hypervariable partition, if one was discovered.
  hyper_partition: Option<usize>,
  /// Minimum penalty paid by any substitution outside `hyper_partition` (for two-tier pruning).
  normal_excess: i64,
  /// Precomputed discretely concave, monotonically non-decreasing `b(m)` for `0 <= m < len`.
  branch_cost: Vec<i64>,
  /// Non-negative concave tail slope used for `m >= branch_cost.len()`.
  branch_tail_slope: i64,
  /// Generation tag bumped when costs are compiled, used to isolate cached rebuild signatures.
  generation: u64,
}

impl ProfiledCosts {
  pub(crate) fn uniform() -> Self {
    Self {
      uniform: true,
      n_states: 0,
      n_partitions: 1,
      canonical: Vec::new(),
      char_index: AsciiTable::from_fn(|_| u8::MAX),
      site_partition: Vec::new(),
      penalties: Vec::new(),
      hyper_partition: None,
      normal_excess: 0,
      branch_cost: Vec::new(),
      branch_tail_slope: 1,
      generation: 0,
    }
  }

  /// Compiles a frozen `ProfiledCosts` table from verified `MatMutationStats` and a matching
  /// `ColumnAssignment`.
  pub(crate) fn compile(
    stats: &MatMutationStats,
    alphabet: &Alphabet,
    assignment: &ColumnAssignment,
    hyper_partition: Option<usize>,
    rate_model: RateModel,
    generation: u64,
    log: &dyn LogSink,
  ) -> Result<Self, Report> {
    let canonical = alphabet.canonical().collect_vec();
    let n_states = canonical.len();
    let seq_len = assignment.length();
    let n_partitions = assignment.n_partitions();

    if stats.partitions.len() != n_partitions {
      return Err(make_internal_report!(
        "Mutation stats have {} partitions, but column assignment has {n_partitions}",
        stats.partitions.len()
      ));
    }
    if let Some(hyper) = hyper_partition
      && hyper >= n_partitions
    {
      return Err(make_internal_report!(
        "Hypervariable partition index {hyper} is out of bounds for {n_partitions} partitions"
      ));
    }
    if n_states < 2 || seq_len == 0 || stats.total_mutations == 0 {
      return Ok(Self::uniform());
    }

    let char_index = AsciiTable::from_fn(|ch| {
      canonical
        .iter()
        .position(|&s| s == ch)
        .and_then(|idx| u8::try_from(idx).ok())
        .unwrap_or(u8::MAX)
    });

    let raw_rates = match rate_model {
      RateModel::Directed => estimate_directed_partition_rates(&stats.partitions, n_states),
      RateModel::ReversibleGtr { sharing } => {
        estimate_gtr_partition_rates(&stats.partitions, n_states, sharing, &InferGtrOptions::default(), log)?
      },
    };

    let (penalties, log_q_max) = normalize_and_quantize_partition_rates(&stats.partitions, &raw_rates, n_states);
    let normal_excess = compute_normal_excess(&penalties, n_partitions, n_states, hyper_partition);
    let (branch_cost, branch_tail_slope) = build_profile_branch_table(seq_len, -log_q_max);

    Ok(Self {
      uniform: false,
      n_states,
      n_partitions,
      canonical,
      char_index,
      site_partition: if n_partitions > 1 {
        assignment.site_partition().to_vec()
      } else {
        Vec::new()
      },
      penalties,
      hyper_partition,
      normal_excess,
      branch_cost,
      branch_tail_slope,
      generation,
    })
  }

  #[inline]
  pub(crate) const fn is_uniform(&self) -> bool {
    self.uniform
  }

  #[inline]
  pub(crate) const fn generation(&self) -> u64 {
    self.generation
  }

  #[cfg(test)]
  #[inline]
  pub(crate) const fn n_partitions(&self) -> usize {
    self.n_partitions
  }

  #[cfg(test)]
  #[inline]
  pub(crate) const fn hyper_partition(&self) -> Option<usize> {
    self.hyper_partition
  }

  #[inline]
  pub(crate) const fn normal_excess(&self) -> i64 {
    self.normal_excess
  }

  #[inline]
  pub(crate) fn partition_of(&self, pos: usize) -> usize {
    if self.site_partition.is_empty() {
      0
    } else {
      self.site_partition.get(pos).copied().unwrap_or(0)
    }
  }

  #[inline]
  pub(crate) fn is_hyper_site(&self, pos: usize) -> bool {
    self.hyper_partition.is_some_and(|hyper| self.partition_of(pos) == hyper)
  }

  /// Non-negative substitution-type penalty for `from -> to` at `pos`.
  #[inline]
  pub(crate) fn transition_penalty(&self, pos: usize, from: AsciiChar, to: AsciiChar) -> i64 {
    if self.uniform || from == to {
      return 0;
    }
    let f = usize::from(self.char_index[from]);
    let t = usize::from(self.char_index[to]);
    if f >= self.n_states || t >= self.n_states {
      return 0;
    }
    let part = self.partition_of(pos);
    let idx = (part * self.n_states + f) * self.n_states + t;
    i64::from(self.penalties.get(idx).copied().unwrap_or(0))
  }

  /// Non-negative substitution-type penalty for a single `Sub`.
  #[inline]
  pub(crate) fn sub_penalty(&self, sub: &Sub) -> i64 {
    self.transition_penalty(sub.pos(), sub.reff(), sub.qry())
  }

  /// Minimum substitution-type penalty to transition from `from` into any canonical state in
  /// `allowed` at `pos` (`0` if `allowed` already contains `from` or contains no canonical state).
  #[inline]
  pub(crate) fn min_allowed_penalty(&self, pos: usize, from: AsciiChar, allowed: StateSet) -> i64 {
    if self.uniform || allowed.contains(from) {
      return 0;
    }
    let f = usize::from(self.char_index[from]);
    if f >= self.n_states {
      return 0;
    }
    let part = self.partition_of(pos);
    let row_offset = (part * self.n_states + f) * self.n_states;
    let mut best = u32::MAX;
    for (t, &state) in self.canonical.iter().enumerate() {
      if allowed.contains(state)
        && let Some(&pen) = self.penalties.get(row_offset + t)
      {
        best = best.min(pen);
      }
    }
    if best == u32::MAX { 0 } else { i64::from(best) }
  }

  /// Concave, monotonically non-decreasing branch-length cost `b(m)` for an edge with `m`
  /// substitutions, with finite saturating linear continuation beyond the precomputed table.
  #[inline]
  pub(crate) fn branch_cost(&self, m: usize) -> i64 {
    if self.uniform {
      return usize_to_i64_saturating(m);
    }
    if let Some(&val) = self.branch_cost.get(m) {
      return val;
    }
    let cap = self.branch_cost.len().saturating_sub(1);
    let base = self.branch_cost.get(cap).copied().unwrap_or(0);
    let extra = usize_to_i64_saturating(m.saturating_sub(cap));
    base.saturating_add(extra.saturating_mul(self.branch_tail_slope))
  }

  /// Additional cost `b(part) + b(total - part) - b(total) >= 0` incurred by splitting an edge of
  /// `total` mutations into two edges of `part` and `total - part` mutations.
  #[inline]
  pub(crate) fn split_cost(&self, total: usize, part: usize) -> i64 {
    if self.uniform || part == 0 || part >= total {
      return 0;
    }
    let split = self
      .branch_cost(part)
      .saturating_add(self.branch_cost(total - part))
      .saturating_sub(self.branch_cost(total));
    split.max(0)
  }

  /// Total edge score from its mutation count and sum of substitution penalties.
  #[inline]
  pub(crate) fn edge_cost_from_parts(&self, count: usize, penalty_sum: i64) -> i64 {
    if self.uniform {
      return usize_to_i64_saturating(count);
    }
    self.branch_cost(count).saturating_add(penalty_sum)
  }

  /// Total score of a single edge with substitutions `subs`.
  #[inline]
  pub(crate) fn edge_cost(&self, subs: &[Sub]) -> i64 {
    if self.uniform {
      return usize_to_i64_saturating(subs.len());
    }
    let mut penalty_sum = 0_i64;
    for sub in subs {
      penalty_sum = penalty_sum.saturating_add(self.sub_penalty(sub));
    }
    self.edge_cost_from_parts(subs.len(), penalty_sum)
  }

  /// Exact whole-tree objective score summed across every edge of `mat`.
  pub(crate) fn tree_score(&self, mat: &Mat) -> i64 {
    if self.uniform {
      return usize_to_i64_saturating(mat.parsimony());
    }
    let mut total = 0_i64;
    for node in mat.preorder() {
      for (_, edge) in mat.children(node) {
        total = total.saturating_add(self.edge_cost(mat.edge_subs(edge)));
      }
    }
    total
  }
}

fn compute_normal_excess(
  penalties: &[u32],
  n_partitions: usize,
  n_states: usize,
  hyper_partition: Option<usize>,
) -> i64 {
  let Some(hyper) = hyper_partition else {
    return 0;
  };
  let mut min_normal = u32::MAX;
  for part in 0..n_partitions {
    if part == hyper {
      continue;
    }
    let off = part * n_states * n_states;
    for from in 0..n_states {
      for to in 0..n_states {
        if from != to {
          min_normal = min_normal.min(penalties[off + from * n_states + to]);
        }
      }
    }
  }
  if min_normal == u32::MAX {
    0
  } else {
    i64::from(min_normal)
  }
}

/// Estimates per-partition directed substitution rates `q^{(g)}_{from -> to}` from `MutationCounts`,
/// shrinking small or uninformative partitions smoothly toward the genome-wide directed shape scaled
/// by each partition's empirical relative rate `mu_g`.
fn estimate_directed_partition_rates(counts: &[MutationCounts], n_states: usize) -> Vec<Vec<f64>> {
  let n_parts = counts.len();
  let k_minus_1 = (n_states - 1).to_f64_exact();

  let mut global_nij = Array2::<f64>::zeros((n_states, n_states));
  let mut global_ti = Array1::<f64>::zeros(n_states);
  let mut global_root = Array1::<f64>::zeros(n_states);
  for c in counts {
    global_nij += &c.nij;
    global_ti += &c.Ti;
    global_root += &c.root_state;
  }

  let mut global_rates = vec![0.0_f64; n_states * n_states];
  for from in 0..n_states {
    let denom = (global_ti[from] + k_minus_1 * GLOBAL_PSEUDOCOUNT).max(1e-12);
    for to in 0..n_states {
      if from != to {
        global_rates[from * n_states + to] = (global_nij[[to, from]] + GLOBAL_PSEUDOCOUNT) / denom;
      }
    }
  }

  // Normalize genome-wide shape to unit mean exit rate across root bases.
  let total_root = global_root.sum();
  let global_mean_exit = if total_root > 0.0 {
    let mut sum = 0.0_f64;
    for from in 0..n_states {
      let exit: f64 = (0..n_states)
        .filter(|&to| to != from)
        .map(|to| global_rates[from * n_states + to])
        .sum();
      sum += (global_root[from] / total_root) * exit;
    }
    sum
  } else {
    1.0
  };
  let shape_norm = if global_mean_exit > 0.0 && global_mean_exit.is_finite() {
    global_mean_exit
  } else {
    1.0
  };
  let global_shape = global_rates.iter().map(|&r| r / shape_norm).collect_vec();

  if n_parts == 1 {
    return vec![global_shape];
  }

  let mut result = Vec::with_capacity(n_parts);
  for c in counts {
    let part_subs = c.nij.sum();
    let part_ti = c.Ti.sum();
    let mu_g = (part_subs + GLOBAL_PSEUDOCOUNT) / (part_ti + GLOBAL_PSEUDOCOUNT).max(1e-12);
    let mut rates = vec![0.0_f64; n_states * n_states];
    for from in 0..n_states {
      let t_from = c.Ti[from];
      for to in 0..n_states {
        if from == to {
          continue;
        }
        let prior_rate = (mu_g * global_shape[from * n_states + to]).max(1e-12);
        let n_obs = c.nij[[to, from]];
        rates[from * n_states + to] =
          (n_obs + PARTITION_SHAPE_SHRINKAGE) / (t_from + PARTITION_SHAPE_SHRINKAGE / prior_rate);
      }
    }
    result.push(rates);
  }
  result
}

/// Estimates per-partition reversible GTR rates `Q^{(g)}_{from -> to} = mu_g * pi^{(g)}_to * W^{(g)}_{to, from}`
/// by reusing `gtr::infer_gtr::common::infer_gtr_group`. Inference errors propagate directly.
fn estimate_gtr_partition_rates(
  counts: &[MutationCounts],
  n_states: usize,
  sharing: GtrSharing,
  options: &InferGtrOptions,
  log: &dyn LogSink,
) -> Result<Vec<Vec<f64>>, Report> {
  let count_refs = counts.iter().collect_vec();
  let results = infer_gtr_group(&count_refs, sharing, options, log)?;
  Ok(
    results
      .into_iter()
      .map(|InferGtrResult { W, pi, mu }| {
        let mu_val = match mu {
          Mu::FromMatrix(v) | Mu::Normalized(v) => v,
        };
        let mut rates = vec![0.0_f64; n_states * n_states];
        for from in 0..n_states {
          for to in 0..n_states {
            if from != to {
              rates[from * n_states + to] = (mu_val * pi[to] * W[[to, from]]).max(1e-12);
            }
          }
        }
        rates
      })
      .collect(),
  )
}

/// Normalizes all partition rate matrices jointly to unit genome-wide mean exit rate across all
/// root bases (`sum_g (L_g / L) * exit_g = 1.0`), returning flattened non-negative integer
/// penalties `round(SCORE_SCALE * (ln(Q_max) - ln(Q^{(g)}_{from -> to})))` and `ln(Q_max)`.
fn normalize_and_quantize_partition_rates(
  counts: &[MutationCounts],
  raw_rates: &[Vec<f64>],
  n_states: usize,
) -> (Vec<u32>, f64) {
  let n_parts = counts.len();
  let total_bases: f64 = counts.iter().map(|c| c.root_state.sum()).sum();
  let mean_exit = if total_bases > 0.0 {
    let mut sum = 0.0_f64;
    for (part, c) in counts.iter().enumerate() {
      let rates = &raw_rates[part];
      for from in 0..n_states {
        let exit: f64 = (0..n_states)
          .filter(|&to| to != from)
          .map(|to| rates[from * n_states + to])
          .sum();
        sum += (c.root_state[from] / total_bases) * exit;
      }
    }
    sum
  } else {
    1.0
  };
  let norm = if mean_exit > 0.0 && mean_exit.is_finite() {
    mean_exit
  } else {
    1.0
  };

  let mut max_rate = 0.0_f64;
  let mut norm_rates = Vec::with_capacity(n_parts * n_states * n_states);
  for rates in raw_rates {
    for &r in rates {
      let nr = r / norm;
      if nr > max_rate {
        max_rate = nr;
      }
      norm_rates.push(nr);
    }
  }
  if max_rate <= 0.0 || !max_rate.is_finite() {
    return (vec![0_u32; n_parts * n_states * n_states], 0.0);
  }

  let log_max = max_rate.ln();
  let mut penalties = vec![0_u32; n_parts * n_states * n_states];
  for part in 0..n_parts {
    let off = part * n_states * n_states;
    for from in 0..n_states {
      for to in 0..n_states {
        if from == to {
          continue;
        }
        let rate = norm_rates[off + from * n_states + to];
        if rate > 0.0 {
          penalties[off + from * n_states + to] = quantize_u32(log_max - rate.ln());
        }
      }
    }
  }
  (penalties, log_max)
}

/// Exact binomial entropy `f(m) = -(m ln(m/L) + (L - m) ln(1 - m/L))` for `0 <= m < L`.
fn binomial_entropy_nats(m: usize, seq_len: usize) -> f64 {
  if m == 0 || seq_len == 0 || m >= seq_len {
    return 0.0;
  }
  let mf = m.to_f64_exact();
  let lf = seq_len.to_f64_exact();
  let p = mf / lf;
  let q = (seq_len - m).to_f64_exact() / lf;
  -(mf * p.ln() + (seq_len - m).to_f64_exact() * q.ln())
}

/// Builds a discretely concave, monotonically non-decreasing branch-cost table `b(m)` from
/// quantized marginal steps `Delta b(m) = round(SCORE_SCALE * (f(m) - f(m - 1) + w_min_nats))`.
fn build_profile_branch_table(seq_len: usize, w_min_nats: f64) -> (Vec<i64>, i64) {
  let cap = seq_len.min(MAX_BRANCH_TABLE);
  let mut table = Vec::with_capacity(cap + 1);
  table.push(0_i64);
  let mut prev_f = 0.0_f64;
  let mut prev_delta = i64::MAX;
  for m in 1..=cap {
    let f = binomial_entropy_nats(m, seq_len);
    let marginal = (f - prev_f) + w_min_nats;
    prev_f = f;
    let delta = if m.saturating_mul(2) <= seq_len && marginal > 0.0 {
      quantize_i64(marginal).min(prev_delta)
    } else {
      0
    };
    prev_delta = delta;
    let last = table.last().copied().unwrap_or(0);
    table.push(last.saturating_add(delta));
  }
  let tail_slope = if cap > 0 { prev_delta } else { 0 };
  (table, tail_slope)
}

fn quantize_u32(nats: f64) -> u32 {
  if !nats.is_finite() || nats <= 0.0 {
    return 0;
  }
  let scaled = f64_to_usize_saturating((nats * SCORE_SCALE).round());
  u32::try_from(scaled).unwrap_or(u32::MAX)
}

fn quantize_i64(nats: f64) -> i64 {
  if !nats.is_finite() || nats <= 0.0 {
    return 0;
  }
  usize_to_i64_saturating(f64_to_usize_saturating((nats * SCORE_SCALE).round()))
}

#[inline]
fn usize_to_i64_saturating(value: usize) -> i64 {
  i64::try_from(value).unwrap_or(i64::MAX)
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::alphabet::alphabet::AlphabetName;
  use crate::build::counts::collect_mat_mutation_stats;
  use crate::partition::resolve::{PartitionLayout, PartitionOrigin};
  use crate::progress::NoopProgress;
  use std::collections::BTreeMap;
  use treetime_graph::graph::Graph;
  use treetime_primitives::Seq;

  fn ch(byte: u8) -> AsciiChar {
    AsciiChar::from_byte_unchecked(byte)
  }

  fn make_seq(s: &str) -> Seq {
    s.bytes().map(AsciiChar::from_byte_unchecked).collect()
  }

  fn sub(reff: u8, pos: usize, qry: u8) -> Sub {
    Sub::new(ch(reff), pos, ch(qry)).expect("valid sub")
  }

  fn star_mat(reference: &str, sample_subs: Vec<Vec<Sub>>) -> Result<Mat, Report> {
    let mut graph = Graph::new();
    let root = graph.add_node();
    let mut subs = Vec::new();
    let mut samples = BTreeMap::new();
    for (idx, edge_subs) in sample_subs.into_iter().enumerate() {
      let leaf = graph.add_node();
      let edge = graph.add_edge(root, leaf)?;
      let e = edge.as_usize();
      if subs.len() <= e {
        subs.resize_with(e + 1, Vec::new);
      }
      subs[e] = edge_subs;
      samples.insert(leaf, idx);
    }
    Ok(Mat::from_parts(graph, root, make_seq(reference), subs, samples))
  }

  #[test]
  fn directed_orientation_and_composition_normalization() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    // AT-rich genome: 80 A, 20 C, 20 G, 80 T (200 bp).
    let mut ref_str = String::new();
    ref_str.push_str(&"A".repeat(80));
    ref_str.push_str(&"C".repeat(20));
    ref_str.push_str(&"G".repeat(20));
    ref_str.push_str(&"T".repeat(80));

    // 20 C->T, 20 A->G, 1 T->C (absent G->A).
    let mut branches = Vec::new();
    for i in 0..20 {
      branches.push(vec![sub(b'C', 80 + i, b'T')]);
      branches.push(vec![sub(b'A', i, b'G')]);
    }
    branches.push(vec![sub(b'T', 120, b'C')]);

    let mat = star_mat(&ref_str, branches)?;
    let assign = ColumnAssignment::whole(200);
    let stats = collect_mat_mutation_stats(&mat, &alphabet, &assign, None)?;
    let costs = ProfiledCosts::compile(&stats, &alphabet, &assign, None, RateModel::Directed, 1, &NoopProgress)?;

    assert!(!costs.is_uniform());
    let pen_ct = costs.transition_penalty(0, ch(b'C'), ch(b'T'));
    let pen_ag = costs.transition_penalty(0, ch(b'A'), ch(b'G'));
    let pen_tc = costs.transition_penalty(0, ch(b'T'), ch(b'C'));
    let pen_ga = costs.transition_penalty(0, ch(b'G'), ch(b'A'));

    // C has 4x smaller exposure than A, so 20 C->T has ~4x higher per-site rate than 20 A->G.
    assert!(pen_ct < pen_ag, "expected pen(C->T)={pen_ct} < pen(A->G)={pen_ag}");
    // Directed asymmetry: C->T is far cheaper than T->C.
    assert!(pen_ct < pen_tc, "expected pen(C->T)={pen_ct} < pen(T->C)={pen_tc}");
    // Absent substitution G->A gets finite shrunk penalty strictly greater than observed transitions.
    assert!(pen_ga > pen_ag && pen_ga < i64::MAX.div_euclid(4), "pen(G->A)={pen_ga}");
    Ok(())
  }

  #[test]
  fn branch_cost_is_monotone_concave_nonnegative_split_and_overflow_safe() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let ref_str = "ACGT".repeat(250); // 1000 bp
    let branches = (0..10).map(|i| vec![sub(b'C', 1 + 4 * i, b'T')]).collect_vec();
    let mat = star_mat(&ref_str, branches)?;
    let assign = ColumnAssignment::whole(1000);
    let stats = collect_mat_mutation_stats(&mat, &alphabet, &assign, None)?;
    let costs = ProfiledCosts::compile(&stats, &alphabet, &assign, None, RateModel::Directed, 1, &NoopProgress)?;

    assert_eq!(costs.branch_cost(0), 0);
    let mut prev_delta = i64::MAX;
    for m in 1..=1200 {
      let delta = costs.branch_cost(m) - costs.branch_cost(m - 1);
      assert!(delta >= 0, "non-monotone at m={m}: delta={delta}");
      assert!(delta <= prev_delta, "non-concave at m={m}: {delta} > {prev_delta}");
      prev_delta = delta;
    }

    for total in [2_usize, 5, 20, 200, 1200] {
      for part in 0..=total {
        let sc = costs.split_cost(total, part);
        assert!(sc >= 0, "negative split_cost({total}, {part}) = {sc}");
      }
    }

    // Continuation far beyond table cap and extreme overflow boundary remain finite and monotone.
    let c_5000 = costs.branch_cost(5000);
    let c_10000 = costs.branch_cost(10_000);
    let c_max = costs.branch_cost(usize::MAX);
    assert!(c_10000 >= c_5000);
    assert!(c_max >= c_10000);
    Ok(())
  }

  #[test]
  fn arbitrary_partitions_shrink_uninformative_group_and_support_reversible_gtr() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    // 6 partitions (exceeding any fixed 4-group limit), with partition 5 completely uninformative.
    let ref_str = "ACGTAC".repeat(20); // 120 bp
    let mut branches = Vec::new();
    for i in 0..10 {
      // Partition 0 (pos % 6 == 0, 'A') mutates frequently A->G; partition 4 mutates hyper-frequently.
      branches.push(vec![sub(b'A', 6 * i, b'G')]);
      branches.push(vec![sub(b'A', 6 * i + 4, b'G')]);
      branches.push(vec![sub(b'A', 6 * i + 4, b'T')]);
    }
    let mat = star_mat(&ref_str, branches)?;
    let layouts = (0..6)
      .map(|p| PartitionLayout {
        number: p + 1,
        name: Some(format!("p{p}")),
        alignment: 1,
        columns: (p..120).step_by(6).collect(),
        origin: PartitionOrigin::default(),
      })
      .collect_vec();
    let assign = ColumnAssignment::from_layouts(120, &layouts)?;
    let stats = collect_mat_mutation_stats(&mat, &alphabet, &assign, None)?;

    let directed = ProfiledCosts::compile(&stats, &alphabet, &assign, Some(4), RateModel::Directed, 7, &NoopProgress)?;
    assert_eq!(directed.n_partitions(), 6);
    assert_eq!(directed.hyper_partition(), Some(4));
    assert!(directed.is_hyper_site(4));
    assert!(!directed.is_hyper_site(0));
    assert!(directed.normal_excess() >= 0);

    // Uninformative partition 5 (zero mutations) gets finite penalties shrunk cleanly.
    let p5_ag = directed.transition_penalty(5, ch(b'A'), ch(b'G'));
    let p4_ag = directed.transition_penalty(4, ch(b'A'), ch(b'G'));
    assert!(p4_ag < p5_ag, "hyper partition 4 ({p4_ag}) should be cheaper than quiet partition 5 ({p5_ag})");

    // Reversible GTR control via infer_gtr_group works on all 6 partitions.
    let rev = ProfiledCosts::compile(
      &stats,
      &alphabet,
      &assign,
      Some(4),
      RateModel::ReversibleGtr {
        sharing: GtrSharing::default(),
      },
      8,
      &NoopProgress,
    )?;
    assert!(!rev.is_uniform());
    assert_eq!(rev.n_partitions(), 6);

    // Ambiguous allowed set picks the cheapest allowed canonical transition.
    // Ambiguous allowed set ('K' = G|T) picks the cheapest allowed canonical transition.
    let allowed = alphabet.char_to_set(ch(b'K'));
    let min_pen = directed.min_allowed_penalty(0, ch(b'A'), allowed);
    let expected = directed
      .transition_penalty(0, ch(b'A'), ch(b'G'))
      .min(directed.transition_penalty(0, ch(b'A'), ch(b'T')));
    assert_eq!(min_pen, expected);
    // Already allowed ('D' = A|G|T) => 0 penalty.
    let includes_from = alphabet.char_to_set(ch(b'D'));
    assert_eq!(directed.min_allowed_penalty(0, ch(b'A'), includes_from), 0);
    Ok(())
  }

  #[test]
  fn handles_tiny_alignments_zero_mutations_and_propagates_gtr_errors() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    // Zero-mutation tree falls back to uniform cleanly.
    let mat_zero = star_mat("ACGT", vec![vec![]])?;
    let assign4 = ColumnAssignment::whole(4);
    let stats_zero = collect_mat_mutation_stats(&mat_zero, &alphabet, &assign4, None)?;
    let costs_zero = ProfiledCosts::compile(&stats_zero, &alphabet, &assign4, None, RateModel::Directed, 1, &NoopProgress)?;
    assert!(costs_zero.is_uniform());

    // 1-bp alignment with 1 mutation does not panic or produce NaN/negative costs.
    let mat_tiny = star_mat("A", vec![vec![sub(b'A', 0, b'C')]])?;
    let assign1 = ColumnAssignment::whole(1);
    let stats_tiny = collect_mat_mutation_stats(&mat_tiny, &alphabet, &assign1, None)?;
    let costs_tiny = ProfiledCosts::compile(&stats_tiny, &alphabet, &assign1, None, RateModel::Directed, 1, &NoopProgress)?;
    assert_eq!(costs_tiny.branch_cost(0), 0);
    assert!(costs_tiny.branch_cost(1) >= 0);

    // Inference errors from infer_gtr_group are propagated visibly rather than swallowed.
    let zero_pc = InferGtrOptions {
      pc: 0.0,
      ..Default::default()
    };
    let err = estimate_gtr_partition_rates(&stats_zero.partitions, alphabet.n_canonical(), GtrSharing::default(), &zero_pc, &NoopProgress);
    assert!(err.is_err(), "expected visible error when pc=0 and Ti=0");
    Ok(())
  }
}
