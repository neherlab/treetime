use crate::testing::metrics::config::PointwiseConfig;
use crate::testing::metrics::pointwise::errors::{PointwiseErrors, compute_pointwise_errors};
use crate::testing::metrics::pointwise::structural::{StructuralErrors, compute_structural_errors};
use crate::testing::metrics::pointwise::tolerance::{ToleranceMetrics, compute_tolerance_metrics};
use deser::Serialize;
use ndarray::Array1;
use treetime_utils::make_error;

#[derive(Debug, Clone, Serialize)]
pub struct PointwiseMetrics {
  pub(crate) total_points: usize,
  pub(crate) dx: f64,
  pub(crate) errors: PointwiseErrors,
  pub(crate) structural: StructuralErrors,
  pub(crate) tolerance: ToleranceMetrics,
}

impl PointwiseMetrics {
  pub(crate) fn new_with_config(
    x: &Array1<f64>,
    actual: &Array1<f64>,
    expected: &Array1<f64>,
    config: &PointwiseConfig,
  ) -> eyre::Result<Self> {
    validate_inputs(x, actual, expected)?;

    let n = x.len();
    let dx = compute_grid_spacing(x)?;

    let errors = compute_pointwise_errors(actual, expected, config)?;
    let structural = compute_structural_errors(x, actual, expected, dx, config)?;
    let tolerance = compute_tolerance_metrics(actual, expected, config)?;

    Ok(Self {
      total_points: n,
      dx,
      errors,
      structural,
      tolerance,
    })
  }
}

fn validate_inputs(x: &Array1<f64>, actual: &Array1<f64>, expected: &Array1<f64>) -> eyre::Result<()> {
  let n = x.len();
  if n < 2 {
    return make_error!("Input arrays must have at least 2 points, got {n}");
  }
  if actual.len() != n {
    return make_error!("Actual array length {} does not match grid length {n}", actual.len());
  }
  if expected.len() != n {
    return make_error!(
      "Expected array length {} does not match grid length {n}",
      expected.len()
    );
  }
  Ok(())
}

fn compute_grid_spacing(x: &Array1<f64>) -> eyre::Result<f64> {
  if x.len() < 2 {
    return make_error!("Cannot compute grid spacing with fewer than 2 points");
  }
  let dx = x[1] - x[0];
  if !dx.is_finite() || dx <= 0.0 {
    return make_error!("Invalid grid spacing: {dx}");
  }
  Ok(dx)
}
