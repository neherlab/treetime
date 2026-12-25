use crate::testing::metrics::config::SpatialConfig;
use crate::testing::metrics::spatial::cumulative::{CumulativeMetrics, compute_cumulative_metrics};
use crate::testing::metrics::spatial::regional::{RegionalMetrics, compute_regional_metrics};
use crate::testing::metrics::spatial::windowed::{WindowedMetrics, compute_windowed_metrics};
use deser::Serialize;
use ndarray::Array1;

#[derive(Debug, Clone, Serialize)]
pub struct SpatialMetrics {
  pub(crate) total_points: usize,
  pub(crate) dx: f64,
  pub(crate) regional: RegionalMetrics,
  pub(crate) windowed: WindowedMetrics,
  pub(crate) cumulative: CumulativeMetrics,
}

impl SpatialMetrics {
  pub(crate) fn new_with_config(
    x: &Array1<f64>,
    actual: &Array1<f64>,
    expected: &Array1<f64>,
    dx: f64,
    config: &SpatialConfig,
  ) -> eyre::Result<Self> {
    let n = x.len();

    let regional = compute_regional_metrics(x, actual, expected, config)?;
    let windowed = compute_windowed_metrics(actual, expected, config)?;
    let cumulative = compute_cumulative_metrics(actual, expected, dx)?;

    Ok(Self {
      total_points: n,
      dx,
      regional,
      windowed,
      cumulative,
    })
  }
}
