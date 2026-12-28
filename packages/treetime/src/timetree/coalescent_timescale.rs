use crate::coalescent::mean_field::{LineageExpectation, SegmentStatistics, TimeSpan};
use crate::coalescent::skyline::{SkylineFit, SkylineParams, expected_log_likelihood, optimize_skyline};
use crate::progress::LogSink;
use crate::timetree::coalescent::{
  CoalescentInputs, CoalescentOutput, CoalescentOutputMode, CoalescentSegmentRow, CoalescentSolve,
};
use crate::{progress_info, progress_warn};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use ndarray::{Array1, array};
use std::sync::Arc;
use treetime_grid::piecewise_constant_fn::PiecewiseConstantFn;
use treetime_primitives::LogLh;
use treetime_utils::make_report;

pub(crate) fn coalescent_timescale(
  mode: CoalescentMode,
  skyline_params: &SkylineParams,
  expectation: &LineageExpectation,
  clock_rate: f64,
  log: &dyn LogSink,
) -> Result<CoalescentTimescale, Report> {
  let n_points = match mode {
    CoalescentMode::Fixed(fixed) => return Ok(fixed_timescale(fixed.years(clock_rate), expectation)),
    CoalescentMode::Disabled | CoalescentMode::Constant => 1,
    CoalescentMode::Skyline => skyline_params.n_points,
  };
  let result = optimize_skyline(
    &SkylineParams {
      n_points,
      ..skyline_params.clone()
    },
    expectation,
    log,
  )
  .wrap_err("Failed to estimate the coalescent timescale")?;
  Ok(CoalescentTimescale {
    schedule: result.tc_schedule,
    report: Some(CoalescentTcReport {
      segment_boundaries: result.segment_boundaries,
      fit: Some(result.fit),
    }),
  })
}

fn fixed_timescale(tc: f64, expectation: &LineageExpectation) -> CoalescentTimescale {
  let TimeSpan { t_min, t_max } = expectation.span();
  CoalescentTimescale {
    report: Some(CoalescentTcReport {
      segment_boundaries: array![t_min, t_max],
      fit: None,
    }),
    ..CoalescentTimescale::constant(tc)
  }
}

pub(crate) fn build_coalescent_output(
  requested: CoalescentMode,
  timescale: &CoalescentTimescale,
  gen_per_year: f64,
  skyline_params: &SkylineParams,
) -> Result<Option<CoalescentOutput>, Report> {
  let Some(mode) = requested.output_mode() else {
    return Ok(None);
  };
  let report = timescale.report.as_ref().ok_or_else(|| {
    make_report!("A coalescent output ({mode:?}) must carry a per-segment report, but none was produced")
  })?;

  let tc_values = timescale.schedule.values().to_vec();
  let boundaries = report.segment_boundaries.to_vec();

  let (n_points, stiffness) = match mode {
    CoalescentOutputMode::Skyline => (Some(skyline_params.n_points), Some(skyline_params.stiffness)),
    CoalescentOutputMode::Fixed | CoalescentOutputMode::Constant => (None, None),
  };
  let confidence_n_std = report.fit.as_ref().map(|_| skyline_params.n_std);

  let output = CoalescentOutput::new(
    CoalescentInputs {
      mode,
      n_points,
      stiffness,
      confidence_n_std,
      gen_per_year,
    },
    &CoalescentSolve {
      segment_boundaries: &boundaries,
      tc_values: &tc_values,
      fit: report.fit.as_ref(),
    },
  )?;
  Ok(Some(output))
}

pub(crate) fn report_coalescent_output(output: &CoalescentOutput, log: &dyn LogSink) {
  let rows = output.rows();
  progress_info!(
    log,
    "Coalescent effective population size (gen_per_year={:.4}, {} segment(s)):",
    output.inputs.gen_per_year,
    rows.len()
  );
  for row in &rows {
    progress_info!(
      log,
      "  segment {}: Tc = {:.6e}  N_e = {:.6e}",
      row.index,
      row.tc_value,
      row.ne_value
    );
  }
  match output.outputs.converged {
    Some(false) => progress_warn!(
      log,
      "The skyline fit of T_c stopped at its iteration limit before it converged, so T_c and N_e are its last \
       estimates. The coalescent outputs mark the fit as unfinished (converged = false) and leave out its \
       confidence limits."
    ),
    Some(true) => rows.iter().for_each(|row| report_left_out_limits(row, log)),
    None => {},
  }
}

fn report_left_out_limits(row: &CoalescentSegmentRow, log: &dyn LogSink) {
  let left_out = [
    ("T_c lower", row.tc_lower),
    ("T_c upper", row.tc_upper),
    ("N_e lower", row.ne_lower),
    ("N_e upper", row.ne_upper),
  ]
  .into_iter()
  .filter_map(|(name, limit)| limit.is_none().then_some(name))
  .join(", ");
  if !left_out.is_empty() {
    progress_warn!(
      log,
      "Coalescent segment {} ({:.4} to {:.4}): the coalescent outputs leave out these confidence limits, which are \
       0 or not finite: {left_out}. The segment may hold no data that bound T_c, or --coalescent-confidence may be \
       very large.",
      row.index,
      row.segment_start,
      row.segment_end
    );
  }
}

pub(crate) struct CoalescentSetup {
  pub mode: CoalescentMode,
  pub skyline_params: SkylineParams,
  pub lineages: Option<LineageModel>,
}

impl CoalescentSetup {
  pub(crate) fn prior_wanted(&self) -> bool {
    self.mode.wants_prior()
  }

  pub(crate) fn rescale_fixed_timescale(&mut self, clock_rate: f64) {
    let (CoalescentMode::Fixed(fixed), Some(lineages)) = (self.mode, self.lineages.as_mut()) else {
      return;
    };
    let report = lineages.timescale.report.take();
    lineages.timescale = CoalescentTimescale {
      report,
      ..CoalescentTimescale::constant(fixed.years(clock_rate))
    };
  }
}

pub(crate) struct LineageModel {
  pub expectation: Arc<LineageExpectation>,
  pub timescale: CoalescentTimescale,
}

pub(crate) struct CoalescentTimescale {
  pub schedule: PiecewiseConstantFn,
  pub report: Option<CoalescentTcReport>,
}

impl CoalescentTimescale {
  pub(crate) fn expected_log_likelihood(&self, expectation: &LineageExpectation) -> LogLh {
    let boundaries = self.report.as_ref().map_or_else(
      || {
        let TimeSpan { t_min, t_max } = expectation.span();
        vec![t_min, t_max]
      },
      |report| report.segment_boundaries.to_vec(),
    );
    let SegmentStatistics {
      pair_integral: i_seg,
      mergers: m_seg,
    } = expectation.segment_statistics(&boundaries);
    expected_log_likelihood(&i_seg, &m_seg, self.schedule.values())
  }

  pub(crate) fn constant(tc: f64) -> Self {
    Self {
      schedule: PiecewiseConstantFn::new(array![], array![tc]),
      report: None,
    }
  }
}

pub(crate) struct CoalescentTcReport {
  pub segment_boundaries: Array1<f64>,
  pub fit: Option<SkylineFit>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CoalescentMode {
  Disabled,
  Fixed(FixedTimescale),
  Constant,
  Skyline,
}

impl CoalescentMode {
  pub(crate) fn wants_prior(self) -> bool {
    self != CoalescentMode::Disabled
  }

  pub(crate) fn reads_lineages(self, resolve_polytomies: bool) -> bool {
    self.wants_prior() || resolve_polytomies
  }

  pub(crate) fn is_optimized(self) -> bool {
    matches!(self, CoalescentMode::Constant | CoalescentMode::Skyline)
  }

  pub(crate) fn output_mode(self) -> Option<CoalescentOutputMode> {
    match self {
      CoalescentMode::Disabled => None,
      CoalescentMode::Fixed(_) => Some(CoalescentOutputMode::Fixed),
      CoalescentMode::Constant => Some(CoalescentOutputMode::Constant),
      CoalescentMode::Skyline => Some(CoalescentOutputMode::Skyline),
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FixedTimescale {
  SubstitutionsPerSite(f64),
  Years(f64),
}

impl FixedTimescale {
  pub fn years(self, clock_rate: f64) -> f64 {
    match self {
      FixedTimescale::SubstitutionsPerSite(tc) => tc / clock_rate,
      FixedTimescale::Years(tc) => tc,
    }
  }
}
