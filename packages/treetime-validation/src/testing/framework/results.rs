use crate::testing::framework::test_case::TestCase;
use crate::testing::metrics::metrics::ValidationMetrics;
use deser::Serialize;
use ndarray::Array1;
use treetime_utils::adapters::ArrayVec;

#[derive(Debug, Clone, Serialize)]
#[deser(rename_all = "kebab-case")]
pub enum TestRunOutcome<T: TestCase> {
  Success(Box<TestResult<T>>),
  Failure(TestFailure<T>),
}

impl<T: TestCase> TestRunOutcome<T> {
  pub(crate) fn success(&self) -> Option<&TestResult<T>> {
    match self {
      Self::Success(result) => Some(result),
      Self::Failure(_) => None,
    }
  }

  pub(crate) const fn failure(&self) -> Option<&TestFailure<T>> {
    match self {
      Self::Success(_) => None,
      Self::Failure(failure) => Some(failure),
    }
  }

  pub(crate) fn execution_time_ms(&self) -> f64 {
    match self {
      Self::Success(result) => result.execution_time_ms,
      Self::Failure(failure) => failure.execution_time_ms,
    }
  }
}

#[derive(Debug, Clone, Serialize)]
pub struct TestResult<T: TestCase> {
  pub(crate) algorithm: String,
  pub(crate) test_case: T,
  pub(crate) execution_time_ms: f64,

  #[deser(as = ArrayVec)]
  pub(crate) f_x_values: Array1<f64>,
  #[deser(as = ArrayVec)]
  pub(crate) f_y_values: Array1<f64>,
  #[deser(as = ArrayVec)]
  pub(crate) g_x_values: Array1<f64>,
  #[deser(as = ArrayVec)]
  pub(crate) g_y_values: Array1<f64>,

  #[deser(as = ArrayVec)]
  pub(crate) evaluation_grid: Array1<f64>,
  #[deser(as = ArrayVec)]
  pub(crate) actual_values: Array1<f64>,
  #[deser(as = ArrayVec)]
  pub(crate) expected_values: Array1<f64>,

  pub(crate) metrics: ValidationMetrics,

  #[deser(skip_serializing_if = Option::is_none)]
  pub(crate) log_scale_actual: Option<f64>,
  #[deser(skip_serializing_if = Option::is_none)]
  pub(crate) log_scale_expected: Option<f64>,
  #[deser(skip_serializing_if = Option::is_none)]
  pub(crate) log_scale_error: Option<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct TestFailure<T: TestCase> {
  pub(crate) algorithm: String,
  pub(crate) test_case: T,
  pub(crate) error: String,
  pub(crate) execution_time_ms: f64,
}
