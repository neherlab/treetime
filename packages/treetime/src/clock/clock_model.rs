use crate::clock::clock_set::ClockSet;
use crate::error::input_error;
use crate::progress::LogSink;
use crate::progress_warn;
use deser::{Deserialize, Serialize};
use eyre::Report;
use getset::Getters;
use log::debug;
use treetime_utils::io::json::{JsonPretty, json_write_str};

pub trait ClockLine {
  fn clock_rate(&self) -> f64;
  fn intercept(&self) -> f64;

  fn clock_deviation(&self, date: f64, div: f64) -> f64 {
    div - (date * self.clock_rate() + self.intercept())
  }
}

#[must_use]
#[derive(Debug, Clone, Getters, Serialize, Deserialize)]
pub struct ClockModel {
  clock_rate: f64,

  intercept: f64,

  #[getset(get = "pub")]
  stats: ClockModelStats,
}

#[expect(
  clippy::same_name_method,
  reason = "the inherent accessor and the trait method return the same field"
)]
impl ClockModel {
  pub fn clock_rate(&self) -> f64 {
    self.clock_rate
  }

  pub fn intercept(&self) -> f64 {
    self.intercept
  }

  pub fn from_regression(regression: &ClockRegression) -> Result<Self, Report> {
    if regression.clock_rate <= 0.0 {
      return Err(input_error(format!(
        "Estimated clock rate is non-positive ({:.6e}).\n\n\
         This means the root-to-tip regression found no positive correlation between \
         sampling dates and genetic divergence, which prevents time-scaled analysis.\n\n\
         Suggestions:\n\
         - Specify a known substitution rate with --clock-rate\n\
         - Verify that sampling dates are correct and span a sufficient time range\n\
         - Check that the alignment has enough informative sites",
        regression.clock_rate
      )));
    }

    Ok(Self::from_regression_unchecked(regression))
  }

  pub(crate) fn from_regression_allow_negative(regression: &ClockRegression, log: &dyn LogSink) -> Self {
    if regression.clock_rate <= 0.0 {
      progress_warn!(
        log,
        "Estimated clock rate is non-positive ({:.6e}). The root-to-tip regression found no positive \
         correlation between sampling dates and genetic divergence. Continuing, but the dates lack a \
         reliable temporal signal; interpret the clock results with caution or specify a known rate with \
         --clock-rate.",
        regression.clock_rate
      );
    }
    Self::from_regression_unchecked(regression)
  }

  fn from_regression_unchecked(regression: &ClockRegression) -> Self {
    Self {
      clock_rate: regression.clock_rate,
      intercept: regression.intercept,
      stats: ClockModelStats::Estimated(RegressionStats {
        chisq: regression.chisq,
        r_val: regression.r_val,
        rate_std: None,
      }),
    }
  }

  pub(crate) fn with_fixed_rate(clock_set: &ClockSet, clock_rate: f64) -> Result<Self, Report> {
    let model = Self::at_fixed_rate(clock_rate)?;
    if clock_set.norm() <= 0.0 {
      return Err(input_error(
        "The clock fit has no dated tip left: every dated tip is a clock outlier or has no date. Run with a larger \
         --clock-filter, or with --clock-filter=0 to skip the outlier filter",
      ));
    }
    Ok(Self {
      intercept: checked_intercept(clock_set, clock_rate)?,
      ..model
    })
  }

  pub(crate) fn at_fixed_rate(clock_rate: f64) -> Result<Self, Report> {
    if !clock_rate.is_finite() || clock_rate <= 0.0 {
      return Err(input_error(format!(
        "Specified clock rate must be positive and finite, got {clock_rate:.6e}.\n\n\
         The clock rate is the expected number of substitutions per site per year.\n\n\
         Suggestions:\n\
         - Provide a positive value, e.g. --clock-rate=0.001\n\
         - Omit --clock-rate to let the rate be estimated from the data"
      )));
    }
    Ok(Self {
      clock_rate,
      intercept: 0.0,
      stats: ClockModelStats::Fixed,
    })
  }

  pub(crate) fn estimated_at_rate(&self, set: &ClockSet, rate_std: Option<f64>) -> Self {
    Self {
      stats: ClockModelStats::Estimated(RegressionStats {
        chisq: set.chisq_fixed_rate(self.clock_rate),
        r_val: set.r_val(),
        rate_std,
      }),
      ..self.clone()
    }
  }

  fn get_regression_stat<T>(&self, f: impl FnOnce(&RegressionStats) -> T) -> Option<T> {
    match &self.stats {
      ClockModelStats::Estimated(stats) => Some(f(stats)),
      ClockModelStats::Fixed => None,
    }
  }

  #[cfg(test)]
  pub(crate) fn chisq(&self) -> Option<f64> {
    self.get_regression_stat(|s| s.chisq)
  }

  pub fn r_val(&self) -> Option<f64> {
    self.get_regression_stat(|s| s.r_val)
  }

  pub fn r_squared(&self) -> Option<f64> {
    self.r_val().map(r_squared)
  }

  pub fn rate_std(&self) -> Option<f64> {
    self.get_regression_stat(|s| s.rate_std).flatten()
  }

  pub(crate) fn date(&self, div: f64) -> f64 {
    (div - self.intercept()) / self.clock_rate()
  }

  pub fn div(&self, date: f64) -> f64 {
    date * self.clock_rate() + self.intercept()
  }

  pub fn t_mrca(&self) -> f64 {
    self.date(0.0)
  }

  #[cfg(test)]
  pub(crate) fn for_testing(clock_rate: f64, intercept: f64) -> Self {
    Self {
      clock_rate,
      intercept,
      stats: ClockModelStats::Fixed,
    }
  }

  #[cfg(test)]
  pub(crate) fn for_testing_with_stats(clock_rate: f64, intercept: f64, stats: ClockModelStats) -> Self {
    Self {
      clock_rate,
      intercept,
      stats,
    }
  }
}

impl ClockLine for ClockModel {
  fn clock_rate(&self) -> f64 {
    self.clock_rate
  }

  fn intercept(&self) -> f64 {
    self.intercept
  }
}

#[must_use]
#[derive(Debug, Clone)]
pub struct ClockRegression {
  clock_rate: f64,
  intercept: f64,
  chisq: f64,
  r_val: f64,
}

impl ClockLine for ClockRegression {
  fn clock_rate(&self) -> f64 {
    self.clock_rate
  }

  fn intercept(&self) -> f64 {
    self.intercept
  }
}

impl TryFrom<&ClockSet> for ClockRegression {
  type Error = Report;

  fn try_from(clock_set: &ClockSet) -> Result<Self, Report> {
    let det = clock_set.determinant();
    if !det.is_finite() {
      return Err(input_error(format!(
        "The root-to-tip regression is not finite (determinant {det}): check the sampling dates and the branch lengths \
         for values out of range"
      )));
    }
    if det <= 0.0 {
      debug!("ClockSet: {}", json_write_str(clock_set, JsonPretty(true))?);
      debug!("ClockSet determinant: {det}");
      return Err(input_error(
        "No variation in sampling dates! Please specify your clock rate explicitly.",
      ));
    }

    let clock_rate = clock_set.clock_rate(det);
    Ok(Self {
      clock_rate,
      intercept: checked_intercept(clock_set, clock_rate)?,
      chisq: clock_set.chisq(),
      r_val: clock_set.r_val(),
    })
  }
}

#[expect(
  clippy::same_name_method,
  reason = "the inherent accessor and the trait method return the same field"
)]
impl ClockRegression {
  pub(crate) fn clock_rate(&self) -> f64 {
    self.clock_rate
  }

  pub(crate) fn intercept(&self) -> f64 {
    self.intercept
  }

  pub(crate) fn chisq(&self) -> f64 {
    self.chisq
  }

  pub(crate) fn r_squared(&self) -> f64 {
    r_squared(self.r_val)
  }
}

fn checked_intercept(clock_set: &ClockSet, clock_rate: f64) -> Result<f64, Report> {
  let intercept = clock_set.intercept(clock_rate);
  if !clock_rate.is_finite() || !intercept.is_finite() {
    return Err(input_error(format!(
      "The root-to-tip regression is not finite (rate {clock_rate}, intercept {intercept}): check the sampling \
       dates and the branch lengths for values out of range"
    )));
  }
  Ok(intercept)
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[deser(rename_all = "kebab-case")]
pub enum ClockModelStats {
  Estimated(RegressionStats),
  Fixed,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegressionStats {
  pub(crate) chisq: f64,
  pub(crate) r_val: f64,
  #[deser(skip_serializing_if = Option::is_none, default)]
  pub(crate) rate_std: Option<f64>,
}

fn r_squared(r_val: f64) -> f64 {
  r_val * r_val
}
