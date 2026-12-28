use crate::coalescent::population_size::effective_population_size;
use crate::coalescent::skyline::{FitOutcome, SkylineFit};
use deser::{Deserialize, Serialize};
use eyre::Report;
use treetime_utils::make_error;

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct CoalescentOutput {
  pub inputs: CoalescentInputs,
  pub outputs: CoalescentOutputs,
}

impl CoalescentOutput {
  pub fn new(inputs: CoalescentInputs, solve: &CoalescentSolve) -> Result<Self, Report> {
    let n = solve.tc_values.len();
    if solve.segment_boundaries.len() != n + 1 {
      return make_error!(
        "Coalescent output expects {} segment boundaries for {n} segment(s), got {}",
        n + 1,
        solve.segment_boundaries.len()
      );
    }
    let band = solve.fit.and_then(|fit| match &fit.outcome {
      FitOutcome::Converged(band) => Some(band),
      FitOutcome::Unfinished => None,
    });
    if let Some(band) = band {
      if band.lower.len() != n || band.upper.len() != n {
        return make_error!(
          "Coalescent band bounds must have one entry per segment ({n}), got lower={}, upper={}",
          band.lower.len(),
          band.upper.len()
        );
      }
    }

    let gen_per_year = inputs.gen_per_year;
    let segments = (0..n)
      .map(|i| {
        let tc_value = solve.tc_values[i];
        let estimate = |scale: &dyn Fn(f64) -> f64| match band {
          Some(band) => Estimate::with_limits(scale(tc_value), scale(band.lower[i]), scale(band.upper[i])),
          None => Estimate::point(scale(tc_value)),
        };
        CoalescentSegment {
          index: i,
          segment: SegmentInterval {
            start: solve.segment_boundaries[i],
            end: solve.segment_boundaries[i + 1],
          },
          tc: estimate(&|tc| tc),
          ne: estimate(&|tc| effective_population_size(tc, gen_per_year)),
        }
      })
      .collect();

    Ok(Self {
      inputs,
      outputs: CoalescentOutputs {
        log_likelihood: solve.fit.map(|fit| fit.log_likelihood.value()),
        converged: solve.fit.map(|fit| matches!(fit.outcome, FitOutcome::Converged(_))),
        segments,
      },
    })
  }

  pub fn rows(&self) -> Vec<CoalescentSegmentRow> {
    self
      .outputs
      .segments
      .iter()
      .map(|segment| CoalescentSegmentRow::new(segment, self.outputs.converged))
      .collect()
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct CoalescentInputs {
  pub mode: CoalescentOutputMode,
  #[deser(skip_serializing_if = Option::is_none)]
  pub n_points: Option<usize>,
  #[deser(skip_serializing_if = Option::is_none)]
  pub stiffness: Option<f64>,
  #[deser(skip_serializing_if = Option::is_none)]
  pub confidence_n_std: Option<f64>,
  pub gen_per_year: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[deser(rename_all = "kebab-case")]
pub enum CoalescentOutputMode {
  Fixed,
  Constant,
  Skyline,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct CoalescentOutputs {
  #[deser(skip_serializing_if = Option::is_none)]
  pub log_likelihood: Option<f64>,
  #[deser(skip_serializing_if = Option::is_none)]
  pub converged: Option<bool>,
  pub segments: Vec<CoalescentSegment>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CoalescentSegmentRow {
  pub index: usize,
  #[deser(rename = "segment.start")]
  pub segment_start: f64,
  #[deser(rename = "segment.end")]
  pub segment_end: f64,
  #[deser(rename = "T_c.value")]
  pub tc_value: f64,
  #[deser(rename = "T_c.lower")]
  pub tc_lower: Option<f64>,
  #[deser(rename = "T_c.upper")]
  pub tc_upper: Option<f64>,
  #[deser(rename = "N_e.value")]
  pub ne_value: f64,
  #[deser(rename = "N_e.lower")]
  pub ne_lower: Option<f64>,
  #[deser(rename = "N_e.upper")]
  pub ne_upper: Option<f64>,
  pub converged: Option<bool>,
}

impl CoalescentSegmentRow {
  fn new(segment: &CoalescentSegment, converged: Option<bool>) -> Self {
    Self {
      index: segment.index + 1,
      segment_start: segment.segment.start,
      segment_end: segment.segment.end,
      tc_value: segment.tc.value,
      tc_lower: segment.tc.lower,
      tc_upper: segment.tc.upper,
      ne_value: segment.ne.value,
      ne_lower: segment.ne.lower,
      ne_upper: segment.ne.upper,
      converged,
    }
  }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct CoalescentSegment {
  pub index: usize,
  pub segment: SegmentInterval,
  #[deser(rename = "T_c")]
  pub tc: Estimate,
  #[deser(rename = "N_e")]
  pub ne: Estimate,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct SegmentInterval {
  pub start: f64,
  pub end: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Estimate {
  value: f64,
  #[deser(skip_serializing_if = Option::is_none)]
  lower: Option<f64>,
  #[deser(skip_serializing_if = Option::is_none)]
  upper: Option<f64>,
}

impl Estimate {
  pub fn point(value: f64) -> Self {
    Self {
      value,
      lower: None,
      upper: None,
    }
  }

  pub fn with_limits(value: f64, lower: f64, upper: f64) -> Self {
    Self {
      value,
      lower: usable_limit(lower),
      upper: usable_limit(upper),
    }
  }
}

fn usable_limit(limit: f64) -> Option<f64> {
  (limit.is_finite() && limit > 0.0).then_some(limit)
}

pub struct CoalescentSolve<'a> {
  pub segment_boundaries: &'a [f64],
  pub tc_values: &'a [f64],
  pub fit: Option<&'a SkylineFit>,
}
