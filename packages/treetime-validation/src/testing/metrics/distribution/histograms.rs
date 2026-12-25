use crate::testing::metrics::config::DistributionConfig;
use crate::testing::metrics::pointwise::errors::PointwiseErrors;
use deser::Serialize;
use ndarray::Array1;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::cast::f64_to_usize_saturating;
use treetime_utils::make_error;

pub(super) fn compute_histogram_metrics(
  pointwise_errors: &PointwiseErrors,
  config: &DistributionConfig,
) -> eyre::Result<HistogramMetrics> {
  let num_bins = config.histogram_bins;
  let abs_error_histogram = compute_error_histogram(
    &pointwise_errors.absolute,
    num_bins,
    HistogramMode::Unsigned { use_log_scale: true },
  )?;
  let rel_error_histogram = compute_error_histogram(
    &pointwise_errors.relative,
    num_bins,
    HistogramMode::Unsigned { use_log_scale: false },
  )?;
  let signed_error_histogram = compute_error_histogram(&pointwise_errors.signed, num_bins, HistogramMode::Signed)?;

  let total_count = abs_error_histogram.bin_counts.iter().sum();

  let max_bin_idx = abs_error_histogram
    .bin_counts
    .iter()
    .enumerate()
    .max_by_key(|&(_, count)| count)
    .map_or(0, |(idx, _)| idx);

  let modal_range = if max_bin_idx < abs_error_histogram.bin_edges.len() - 1 {
    (
      abs_error_histogram.bin_edges[max_bin_idx],
      abs_error_histogram.bin_edges[max_bin_idx + 1],
    )
  } else {
    (0.0, 0.0)
  };

  let spread_measure = if let [first, .., last] = abs_error_histogram.bin_edges.as_slice() {
    last - first
  } else {
    0.0
  };

  let summary = HistogramSummary {
    total_count,
    modal_range,
    spread_measure,
  };

  Ok(HistogramMetrics {
    abs_error_histogram,
    rel_error_histogram,
    signed_error_histogram,
    summary,
  })
}

#[derive(Debug, Clone, Serialize)]
pub struct HistogramMetrics {
  pub(crate) abs_error_histogram: ErrorHistogram,
  pub(crate) rel_error_histogram: ErrorHistogram,
  pub(crate) signed_error_histogram: ErrorHistogram,
  pub(crate) summary: HistogramSummary,
}

#[derive(Debug, Clone, Serialize)]
pub struct HistogramSummary {
  total_count: usize,
  modal_range: (f64, f64),
  spread_measure: f64,
}

fn compute_error_histogram(errors: &Array1<f64>, num_bins: usize, mode: HistogramMode) -> eyre::Result<ErrorHistogram> {
  if num_bins == 0 {
    return make_error!("Number of histogram bins must be positive");
  }

  let use_log_scale = matches!(mode, HistogramMode::Unsigned { use_log_scale: true });

  let valid_errors: Vec<f64> = match mode {
    HistogramMode::Unsigned { .. } => errors.iter().copied().filter(|&x| x > 0.0 && x.is_finite()).collect(),
    HistogramMode::Signed => errors.iter().copied().filter(|&x| x.is_finite()).collect(),
  };

  if valid_errors.is_empty() {
    return Ok(ErrorHistogram {
      bin_edges: vec![0.0; num_bins + 1],
      bin_counts: vec![0; num_bins],
      bin_centers: vec![0.0; num_bins],
    });
  }

  let (min_val, max_val) = if use_log_scale {
    let min_log = valid_errors
      .iter()
      .copied()
      .map(|x| x.log10())
      .fold(f64::INFINITY, f64::min);
    let max_log = valid_errors
      .iter()
      .copied()
      .map(|x| x.log10())
      .fold(f64::NEG_INFINITY, f64::max);
    (min_log, max_log)
  } else {
    let min_val = valid_errors.iter().copied().fold(f64::INFINITY, f64::min);
    let max_val = valid_errors.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    (min_val, max_val)
  };

  let range = max_val - min_val;
  let bin_width = if range > 0.0 {
    range / num_bins.to_f64_exact()
  } else {
    1.0
  };

  let mut bin_edges = Vec::with_capacity(num_bins + 1);
  for i in 0..=num_bins {
    bin_edges.push(min_val + i.to_f64_exact() * bin_width);
  }

  let mut bin_counts = vec![0_usize; num_bins];
  for &err in &valid_errors {
    let val = if use_log_scale { err.log10() } else { err };
    let bin_idx = f64_to_usize_saturating(((val - min_val) / bin_width).floor());
    let bin_idx = bin_idx.min(num_bins - 1);
    bin_counts[bin_idx] += 1;
  }

  let bin_centers: Vec<f64> = (0..num_bins)
    .map(|i| f64::midpoint(bin_edges[i], bin_edges[i + 1]))
    .collect();

  Ok(ErrorHistogram {
    bin_edges,
    bin_counts,
    bin_centers,
  })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HistogramMode {
  Unsigned { use_log_scale: bool },
  Signed,
}

#[derive(Debug, Clone, Serialize)]
pub struct ErrorHistogram {
  pub(crate) bin_edges: Vec<f64>,
  pub(crate) bin_counts: Vec<usize>,
  pub(crate) bin_centers: Vec<f64>,
}
