use crate::testing::metrics::aggregate::domain_agreement::error_stats::{
  AbsoluteErrorStats, RelativeErrorStats, compute_absolute_error_statistics, compute_relative_error_statistics,
};
use crate::testing::metrics::aggregate::domain_agreement::peak_metrics::{PeakMetrics, compute_peak_metrics};
use crate::testing::metrics::aggregate::domain_agreement::quality_metrics::{
  QualityMetrics, compute_correlation, compute_mass_error, compute_max_log_error, compute_quantile_error,
  compute_r_squared, compute_relative_l1_norm_error, compute_relative_l2_norm_error, compute_relative_linf_norm_error,
  compute_rmse, compute_symmetry_error,
};
use crate::testing::metrics::aggregate::domain_agreement::tolerance::{
  MaxErrorLocation, compute_tolerance_counts, find_max_error_location,
};
use crate::testing::metrics::config::ToleranceThresholds;
use bon::bon;
use deser::Serialize;
use ndarray::Array1;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::make_error;

#[derive(Debug, Clone, Serialize)]
pub struct DomainAgreementMetrics {
  pub(crate) total_points: usize,
  pub(crate) abs_error_stats: AbsoluteErrorStats,
  pub(crate) rel_error_stats: RelativeErrorStats,
  pub(crate) quality_metrics: QualityMetrics,
  pub(crate) peak_metrics: PeakMetrics,
  pub(crate) max_error_location: MaxErrorLocation,
  pub(crate) abs_tolerance_fractions: [f64; 3],
  pub(crate) rel_tolerance_fractions: [f64; 3],
  pub(crate) overall_assessment: AgreementAssessment,
}

#[bon]
impl DomainAgreementMetrics {
  #[builder]
  pub(crate) fn new(
    x: &Array1<f64>,
    actual: &Array1<f64>,
    expected: &Array1<f64>,
    thresholds: Option<&ToleranceThresholds>,
  ) -> eyre::Result<Self> {
    let default_thresholds = ToleranceThresholds::default();
    let thresholds = thresholds.unwrap_or(&default_thresholds);
    let total_points = actual.len();

    if actual.len() != expected.len() || actual.len() != x.len() {
      return make_error!(
        "Input arrays must have same length: actual={}, expected={}, x={}",
        actual.len(),
        expected.len(),
        x.len()
      );
    }

    if total_points == 0 {
      return make_error!("Input arrays cannot be empty");
    }

    let abs_error_stats = compute_absolute_error_statistics(actual, expected);
    let rel_error_stats = compute_relative_error_statistics(actual, expected);
    let rmse = compute_rmse(actual, expected);
    let r_squared = compute_r_squared(actual, expected);
    let correlation = compute_correlation(actual, expected);
    let mass_error = compute_mass_error(x, actual, expected);
    let rel_l2_error = compute_relative_l2_norm_error(actual, expected);
    let rel_l1_error = compute_relative_l1_norm_error(actual, expected);
    let rel_linf_error = compute_relative_linf_norm_error(actual, expected);
    let max_log_error = compute_max_log_error(actual, expected, 1e-300);
    let symmetry_error = compute_symmetry_error(x, actual);
    let quantile_95_error = compute_quantile_error(actual, expected, 0.95);
    let peak_metrics = compute_peak_metrics(x, actual, expected)?;

    let quality_metrics = QualityMetrics {
      rmse,
      r_squared,
      correlation,
      mass_error,
      rel_l2_error,
      rel_l1_error,
      rel_linf_error,
      max_log_error,
      symmetry_error,
      quantile_95_error,
    };

    let tolerance_counts = compute_tolerance_counts(actual, expected, thresholds);
    let max_error_location = find_max_error_location(x, actual, expected);

    let overall_assessment = compute_overall_assessment(quality_metrics.r_squared, &thresholds.r2_thresholds);

    let fraction = |count: usize| count.to_f64_exact() / total_points.to_f64_exact();
    let abs_tolerance_fractions = tolerance_counts.within_abs_tolerances.map(fraction);
    let rel_tolerance_fractions = tolerance_counts.within_rel_tolerances.map(fraction);

    Ok(Self {
      total_points,
      abs_error_stats,
      rel_error_stats,
      quality_metrics,
      peak_metrics,
      max_error_location,
      abs_tolerance_fractions,
      rel_tolerance_fractions,
      overall_assessment,
    })
  }
}

fn compute_overall_assessment(r2: f64, thresholds: &[f64; 3]) -> AgreementAssessment {
  if r2 >= thresholds[0] {
    AgreementAssessment::Excellent
  } else if r2 >= thresholds[1] {
    AgreementAssessment::VeryGood
  } else if r2 >= thresholds[2] {
    AgreementAssessment::Good
  } else {
    AgreementAssessment::Poor
  }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[deser(rename_all = "kebab-case")]
pub enum AgreementAssessment {
  Excellent,
  VeryGood,
  Good,
  Poor,
}
