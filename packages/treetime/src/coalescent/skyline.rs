use crate::coalescent::mean_field::{LineageExpectation, SegmentStatistics, TimeSpan};
use crate::make_error;
use crate::progress::LogSink;
use crate::progress_info;
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2, array};
use ndarray_linalg::layout::MatrixLayout;
use ndarray_linalg::{SolveTridiagonal, Tridiagonal};
use std::iter::successors;
use treetime_grid::piecewise_constant_fn::PiecewiseConstantFn;
use treetime_primitives::LogLh;
use treetime_utils::array::ndarray::exp;
use treetime_utils::cast::ToF64Exact;

pub(crate) fn optimize_skyline(
  params: &SkylineParams,
  expectation: &LineageExpectation,
  log: &dyn LogSink,
) -> Result<SkylineResult, Report> {
  if params.n_points < 1 {
    return make_error!(
      "Skyline optimization requires at least 1 segment, got {}",
      params.n_points
    );
  }
  if !(params.n_std.is_finite() && params.n_std >= 0.0) {
    return make_error!(
      "Skyline confidence must be finite and nonnegative, got {}",
      params.n_std
    );
  }

  progress_info!(
    log,
    "Starting skyline optimization with {} segments, stiffness={}",
    params.n_points,
    params.stiffness
  );

  let TimeSpan { t_min, t_max } = expectation.span();
  let boundaries = equal_width_boundaries(t_min, t_max, params.n_points);
  let SegmentStatistics {
    pair_integral: i_seg,
    mergers: m_seg,
  } = expectation.segment_statistics(&boundaries);

  let i_tot: f64 = i_seg.iter().sum();
  let m_tot: f64 = m_seg.iter().sum();
  if !(m_tot > 0.0 && i_tot > 0.0 && i_tot.is_finite()) {
    return make_error!(
      "Cannot estimate a coalescent Tc: the tree is degenerate for the coalescent \
       (pairwise-rate integral = {i_tot:.6e}, mergers = {m_tot:.6e}). This means the \
       tree has effectively no time span or no internal mergers. Provide a fixed Tc via \
       --coalescent, or run without a coalescent prior."
    );
  }

  let solution = solve_log_tc(&i_seg, &m_seg, params.stiffness, params.tolerance, params.max_iter)?;

  let tc_values = Array1::from_iter(solution.z.iter().map(|&zi| zi.exp()));
  let outcome = match solution.unfinished {
    None => FitOutcome::Converged(skyline_confidence_band(&solution.hessian, params.n_std, &tc_values)?),
    Some(_) => FitOutcome::Unfinished,
  };
  let tc_schedule = PiecewiseConstantFn::new(
    Array1::from(boundaries[1..boundaries.len() - 1].to_vec()),
    tc_values.clone(),
  )?;
  let log_likelihood = expected_log_likelihood(&i_seg, &m_seg, &tc_values);

  match solution.unfinished {
    None => progress_info!(
      log,
      "Skyline optimization converged: log_likelihood={:.4}",
      log_likelihood.value()
    ),
    Some(UnfinishedCause::IterationLimit) => progress_info!(
      log,
      "Skyline optimization stopped unfinished at its limit of {} iterations: log_likelihood={:.4}",
      params.max_iter,
      log_likelihood.value()
    ),
    Some(UnfinishedCause::Stalled) => progress_info!(
      log,
      "Skyline optimization stopped unfinished: no trial step along the Newton direction met the Armijo \
       condition; log_likelihood={:.4}",
      log_likelihood.value()
    ),
  }
  progress_info!(log, "Skyline Tc(t) trajectory ({} segments):", tc_values.len());
  for (i, &tc) in tc_values.iter().enumerate() {
    let band = match &outcome {
      FitOutcome::Converged(band) => format!(" [{:.6e}, {:.6e}]", band.lower[i], band.upper[i]),
      FitOutcome::Unfinished => String::new(),
    };
    progress_info!(
      log,
      "  segment {}: [{:.4}, {:.4}]  Tc = {tc:.6e}{band}",
      i + 1,
      boundaries[i],
      boundaries[i + 1]
    );
  }

  Ok(SkylineResult {
    tc_schedule,
    segment_boundaries: Array1::from(boundaries),
    fit: SkylineFit {
      log_likelihood,
      outcome,
    },
  })
}

pub(crate) fn expected_log_likelihood(i_seg: &[f64], m_seg: &[f64], tc_values: &Array1<f64>) -> LogLh {
  LogLh::new(
    -izip!(i_seg, m_seg, tc_values)
      .map(|(&i, &m, &tc)| i / tc + m * tc.ln())
      .sum::<f64>(),
  )
}

#[derive(Debug, Clone)]
pub struct SkylineParams {
  pub(crate) n_points: usize,
  pub(crate) stiffness: f64,
  pub(crate) tolerance: f64,
  pub(crate) max_iter: u64,
  pub(crate) n_std: f64,
}

impl Default for SkylineParams {
  fn default() -> Self {
    Self {
      n_points: 20,
      stiffness: 2.0,
      tolerance: 1e-8,
      max_iter: 100,
      n_std: 2.0,
    }
  }
}

#[derive(Debug, Clone)]
pub struct SkylineResult {
  pub(crate) tc_schedule: PiecewiseConstantFn,
  pub(crate) segment_boundaries: Array1<f64>,
  pub(crate) fit: SkylineFit,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SkylineFit {
  pub log_likelihood: LogLh,
  pub outcome: FitOutcome,
}

#[derive(Debug, Clone, PartialEq)]
pub enum FitOutcome {
  Converged(TcBand),
  Unfinished,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TcBand {
  pub lower: Array1<f64>,
  pub upper: Array1<f64>,
}

fn equal_width_boundaries(t_min: f64, t_max: f64, n_seg: usize) -> Vec<f64> {
  let n_seg = n_seg.max(1);
  let mut boundaries: Vec<f64> = (0..=n_seg)
    .map(|k| t_min + (t_max - t_min) * (k.to_f64_exact() / n_seg.to_f64_exact()))
    .collect();
  boundaries[0] = t_min;
  boundaries[n_seg] = t_max;
  boundaries
}

pub(crate) fn solve_log_tc(
  i_seg: &[f64],
  m_seg: &[f64],
  stiffness: f64,
  tolerance: f64,
  max_iter: u64,
) -> Result<LogTcSolution, Report> {
  let n = i_seg.len();

  let i_tot: f64 = i_seg.iter().sum();
  let m_tot: f64 = m_seg.iter().sum();
  let z_pooled = if i_tot > 0.0 && m_tot > 0.0 {
    (i_tot / m_tot).ln()
  } else {
    0.0
  };
  let mut z: Vec<f64> = (0..n)
    .map(|k| {
      let zk = (i_seg[k] / m_seg[k]).ln();
      if zk.is_finite() { zk } else { z_pooled }
    })
    .collect();

  if n == 1 {
    let hessian = skyline_hessian(&z, i_seg, stiffness)?;
    return Ok(LogTcSolution {
      z,
      hessian,
      unfinished: None,
    });
  }
  if stiffness <= 0.0 {
    return make_error!(
      "Skyline optimization requires positive stiffness for more than one segment, got {}",
      stiffness
    );
  }

  let mut stalled = false;
  for _ in 0..max_iter {
    let gradient = skyline_gradient(&z, i_seg, m_seg, stiffness);
    let step = newton_step(&z, &gradient, i_seg, stiffness)?;
    if max_abs(&step) < tolerance {
      break;
    }
    let Some(z_new) = descend(&z, &gradient, &step, i_seg, m_seg, stiffness) else {
      stalled = true;
      break;
    };
    z = z_new;
  }

  let gradient = skyline_gradient(&z, i_seg, m_seg, stiffness);
  let unfinished = (max_abs(&newton_step(&z, &gradient, i_seg, stiffness)?) >= tolerance).then_some(if stalled {
    UnfinishedCause::Stalled
  } else {
    UnfinishedCause::IterationLimit
  });
  let hessian = skyline_hessian(&z, i_seg, stiffness)?;
  Ok(LogTcSolution { z, hessian, unfinished })
}

pub(crate) struct LogTcSolution {
  pub(crate) z: Vec<f64>,
  hessian: Tridiagonal<f64>,
  pub(crate) unfinished: Option<UnfinishedCause>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum UnfinishedCause {
  IterationLimit,
  Stalled,
}

fn newton_step(z: &[f64], gradient: &Array1<f64>, i_seg: &[f64], stiffness: f64) -> Result<Array1<f64>, Report> {
  let step = skyline_hessian(z, i_seg, stiffness)?
    .solve_tridiagonal(gradient)
    .wrap_err("Failed to solve the skyline Hessian system")?;
  Ok(-step)
}

fn descend(
  z: &[f64],
  gradient: &Array1<f64>,
  step: &Array1<f64>,
  i_seg: &[f64],
  m_seg: &[f64],
  stiffness: f64,
) -> Option<Vec<f64>> {
  let moved = |alpha: f64| izip!(z, step).map(|(&zi, &di)| zi + alpha * di).collect_vec();
  let slope: f64 = izip!(gradient, step).map(|(&gi, &di)| gi * di).sum();
  if -slope <= skyline_cost_rounding(z, i_seg, m_seg, stiffness) {
    return Some(moved(1.0));
  }
  let c0 = skyline_cost(z, i_seg, m_seg, stiffness);
  successors(Some(1.0_f64), |alpha| Some(alpha * 0.5))
    .take_while(|&alpha| alpha >= 1e-12)
    .find_map(|alpha| {
      let z_new = moved(alpha);
      (z_new != z && skyline_cost(&z_new, i_seg, m_seg, stiffness) <= c0 + 1e-4 * alpha * slope).then_some(z_new)
    })
}

fn max_abs(values: &Array1<f64>) -> f64 {
  values.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()))
}

fn skyline_gradient(z: &[f64], i_seg: &[f64], m_seg: &[f64], stiffness: f64) -> Array1<f64> {
  let n = z.len();
  let mut gradient = Array1::from_iter((0..n).map(|i| -i_seg[i] * (-z[i]).exp() + m_seg[i]));

  for i in 0..n - 1 {
    let difference = z[i] - z[i + 1];
    gradient[i] += stiffness * difference;
    gradient[i + 1] -= stiffness * difference;
  }
  gradient
}

pub(crate) fn skyline_hessian(z: &[f64], i_seg: &[f64], stiffness: f64) -> Result<Tridiagonal<f64>, Report> {
  let n = z.len();
  let matrix_size = i32::try_from(n).wrap_err("Skyline segment count exceeds the linear algebra limit")?;
  let mut diagonal: Vec<f64> = (0..n).map(|i| i_seg[i] * (-z[i]).exp()).collect();
  for i in 0..n - 1 {
    diagonal[i] += stiffness;
    diagonal[i + 1] += stiffness;
  }
  let off_diagonal = vec![-stiffness; n - 1];

  Ok(Tridiagonal {
    l: MatrixLayout::C {
      row: matrix_size,
      lda: matrix_size,
    },
    dl: off_diagonal.clone(),
    d: diagonal,
    du: off_diagonal,
  })
}

fn skyline_confidence_band(hessian: &Tridiagonal<f64>, n_std: f64, tc_values: &Array1<f64>) -> Result<TcBand, Report> {
  let log_tc_variances = marginal_log_tc_variances(hessian)?;
  let band_factors = exp(&(log_tc_variances.mapv(f64::sqrt) * n_std));
  Ok(TcBand {
    lower: tc_values / &band_factors,
    upper: tc_values * &band_factors,
  })
}

pub(crate) fn marginal_log_tc_variances(hessian: &Tridiagonal<f64>) -> Result<Array1<f64>, Report> {
  let n = hessian.d.len();
  let log_tc_variances = if n == 1 {
    array![1.0 / hessian.d[0]]
  } else {
    hessian
      .solve_tridiagonal(&Array2::eye(n))
      .wrap_err("Failed to invert the skyline Hessian")?
      .diag()
      .to_owned()
  };
  if log_tc_variances
    .iter()
    .any(|variance| !variance.is_finite() || *variance <= 0.0)
  {
    return make_error!("Skyline Hessian inverse contains a nonpositive or non-finite variance");
  }
  Ok(log_tc_variances)
}

fn skyline_cost(z: &[f64], i_seg: &[f64], m_seg: &[f64], stiffness: f64) -> f64 {
  let data: f64 = (0..z.len()).map(|i| i_seg[i] * (-z[i]).exp() + m_seg[i] * z[i]).sum();
  let penalty: f64 = z.windows(2).map(|w| (w[1] - w[0]).powi(2)).sum::<f64>() * 0.5 * stiffness;
  data + penalty
}

fn skyline_cost_rounding(z: &[f64], i_seg: &[f64], m_seg: &[f64], stiffness: f64) -> f64 {
  let data: f64 = (0..z.len())
    .map(|i| (i_seg[i] * (-z[i]).exp()).abs() + (m_seg[i] * z[i]).abs())
    .sum();
  let penalty: f64 = z.windows(2).map(|w| (w[1] - w[0]).powi(2)).sum::<f64>() * 0.5 * stiffness;
  (3 * z.len()).to_f64_exact() * f64::EPSILON * (data + penalty)
}
