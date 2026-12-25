use crate::make_error;
use bon::bon;
use eyre::Report;
use getset::{CopyGetters, Getters};
use ndarray::{Array1, Array2, ArrayView1, ArrayView2, Axis, Zip};
use ndarray_linalg::Eigh;
use ndarray_linalg::UPLO::Lower;
use num_traits::abs;
use treetime_utils::array::ndarray::{clamp_min, outer};
use treetime_utils::cast::ToF64Exact;

const NORMALIZATION_TOLERANCE: f64 = 1e-12;

#[derive(Clone, Debug, PartialEq, Getters, CopyGetters)]
pub struct GTR {
  #[getset(get_copy = "pub")]
  mu: f64,
  #[getset(get = "pub")]
  W: Array2<f64>,
  #[getset(get = "pub")]
  pi: Array1<f64>,
  eigvals: Array1<f64>,
  #[getset(get = "pub(crate)")]
  v: Array2<f64>,
  #[getset(get = "pub(crate)")]
  v_inv: Array2<f64>,
  unit_decay_rate: Option<f64>,
}

#[bon]
impl GTR {
  #[builder]
  pub fn new(n_states: usize, mu: Mu, W: Option<Array2<f64>>, pi: Array1<f64>) -> Result<Self, Report> {
    let n = n_states;
    check_parameters(n, W.as_ref(), &pi, mu.value())?;

    let W = {
      let W = W.unwrap_or_else(|| {
        let mut W = Array2::<f64>::ones([n, n]);
        W.diag_mut().fill(0.0);
        W
      });
      let mut W = Zip::from(&W).and(W.t()).map_collect(|&w, &w_t| w.midpoint(w_t));
      W.diag_mut().fill(0.0);
      W
    };

    let pi = {
      let pi_sum = pi.sum();
      pi / pi_sum
    };
    if !pi.iter().all(|&p| p.is_finite() && p > 0.0) {
      return make_error!("Normalized equilibrium frequencies (pi) must be finite and positive, got {pi}");
    }

    let average_rate = avg_transition(&W, &pi);
    if !(average_rate.is_finite() && average_rate > 0.0) {
      return make_error!(
        "Average substitution rate of the substitution matrix (W) under the equilibrium frequencies (pi) must be positive, got {average_rate}"
      );
    }
    let mu = match mu {
      Mu::FromMatrix(mu) => mu * average_rate,
      Mu::Normalized(mu) => mu,
    };
    validate_mu(mu)?;
    let W = W / average_rate;

    Self::from_parts(mu, W, pi)
  }

  pub fn from_normalized(n_states: usize, mu: f64, W: Array2<f64>, pi: Array1<f64>) -> Result<Self, Report> {
    check_parameters(n_states, Some(&W), &pi, mu)?;
    if W != W.t() || W.diag().iter().any(|&w| w != 0.0) {
      return make_error!("Substitution matrix (W) must be symmetric with a zero diagonal, got {W}");
    }
    let pi_sum = pi.sum();
    if (pi_sum - 1.0).abs() > NORMALIZATION_TOLERANCE {
      return make_error!("Equilibrium frequencies (pi) must sum to 1, got a sum of {pi_sum}");
    }
    let average_rate = avg_transition(&W, &pi);
    if (average_rate - 1.0).abs() > NORMALIZATION_TOLERANCE {
      return make_error!(
        "Average substitution rate of the substitution matrix (W) under the equilibrium frequencies (pi) must be 1, got {average_rate}"
      );
    }
    Self::from_parts(mu, W, pi)
  }

  fn from_parts(mu: f64, W: Array2<f64>, pi: Array1<f64>) -> Result<Self, Report> {
    let unit_decay_rate = has_equal_positive_exchangeabilities(&W).then(|| W[[0, 1]]);
    let (eigvals, v, v_inv) = eig_single_site(&W, pi.view())?;
    Ok(Self {
      mu,
      W,
      pi,
      eigvals,
      v,
      v_inv,
      unit_decay_rate,
    })
  }

  pub(crate) fn certified_decay_rate(&self) -> Option<f64> {
    self.unit_decay_rate.map(|unit_decay_rate| unit_decay_rate * self.mu)
  }

  pub(crate) fn set_mu(&mut self, mu: f64) -> Result<(), Report> {
    validate_mu(mu)?;
    self.mu = mu;
    Ok(())
  }

  pub(crate) fn rate_eigvals(&self) -> Array1<f64> {
    self.rate_eigvals_at(1.0, 1.0)
  }

  pub(crate) fn expQt_with_rate(&self, t: f64, rate: f64) -> Array2<f64> {
    let exp_lt = self.exp_rate_eigvals(rate, t);
    let scaled_v_inv = &self.v_inv * &exp_lt.view().insert_axis(Axis(1));
    let Qt = self.v.dot(&scaled_v_inv);
    clamp_min(&Qt, 0.0)
  }

  pub(crate) fn evolve(&self, profile: &Array2<f64>, t: f64, return_log: bool) -> Array2<f64> {
    let res = if profile.nrows() < self.eigvals.len() {
      let exp_lt = self.exp_rate_eigvals(1.0, t);
      in_eigenbasis(
        profile,
        &self.v_inv.t(),
        &exp_lt.view().insert_axis(Axis(0)),
        &self.v.t(),
      )
    } else {
      profile.dot(&self.expQt(t).t())
    };
    if return_log { res.mapv(f64::ln) } else { res }
  }

  pub(crate) fn propagate_profile(&self, profile: &Array2<f64>, t: f64, return_log: bool) -> Array2<f64> {
    let res = if profile.nrows() < self.eigvals.len() {
      let exp_lt = self.exp_rate_eigvals(1.0, t);
      in_eigenbasis(
        profile,
        &self.v.view(),
        &exp_lt.view().insert_axis(Axis(0)),
        &self.v_inv.view(),
      )
    } else {
      profile.dot(&self.expQt(t))
    };
    if return_log { res.mapv(f64::ln) } else { res }
  }

  pub(crate) fn expQt(&self, t: f64) -> Array2<f64> {
    self.expQt_with_rate(t, 1.0)
  }

  fn rate_eigvals_at(&self, rate: f64, t: f64) -> Array1<f64> {
    self.mu * rate * t * &self.eigvals
  }

  fn exp_rate_eigvals(&self, rate: f64, t: f64) -> Array1<f64> {
    self.rate_eigvals_at(rate, t).mapv_into(f64::exp)
  }
}

#[derive(Copy, Clone, Debug, PartialEq)]
pub enum Mu {
  FromMatrix(f64),
  Normalized(f64),
}

impl Mu {
  pub(crate) fn value(self) -> f64 {
    match self {
      Self::FromMatrix(mu) | Self::Normalized(mu) => mu,
    }
  }
}

fn check_parameters(n: usize, W: Option<&Array2<f64>>, pi: &Array1<f64>, mu: f64) -> Result<(), Report> {
  if pi.shape() != [n] {
    return make_error!(
      "Length of equilibrium frequency vector (pi) is {}, expected {n}",
      pi.len()
    );
  }
  if !(pi.iter().all(|&p| p.is_finite() && p > 0.0) && pi.sum().is_finite()) {
    return make_error!("Equilibrium frequencies (pi) must be finite and positive with a finite sum, got {pi}");
  }
  if let Some(W) = W {
    if W.shape() != [n, n] {
      return make_error!(
        "Dimensions of substitution matrix (W) are {:?}, expected [{n}, {n}]",
        W.shape()
      );
    }
    if !W.iter().all(|&w| w.is_finite() && w >= 0.0) {
      return make_error!("Substitution matrix (W) must contain finite non-negative entries, got {W}");
    }
  }
  validate_mu(mu)
}

pub(crate) fn avg_transition(W: &Array2<f64>, pi: &Array1<f64>) -> f64 {
  pi.dot(W).dot(pi)
}

fn validate_mu(mu: f64) -> Result<(), Report> {
  if mu.is_finite() && mu >= 0.0 {
    Ok(())
  } else {
    make_error!("Substitution rate (mu) must be finite and non-negative, got {mu}")
  }
}

#[expect(
  clippy::float_cmp,
  reason = "the single decay rate certificate requires exactly equal exchangeabilities, without tolerance"
)]
fn has_equal_positive_exchangeabilities(W: &Array2<f64>) -> bool {
  let mut off_diagonal = W.indexed_iter().filter(|&((i, j), _)| i != j).map(|(_, &w)| w);
  off_diagonal
    .next()
    .is_some_and(|first| first > 0.0 && off_diagonal.all(|w| w == first))
}

fn in_eigenbasis(
  profile: &Array2<f64>,
  into_eigenbasis: &ArrayView2<'_, f64>,
  exp_lt: &ArrayView2<'_, f64>,
  out_of_eigenbasis: &ArrayView2<'_, f64>,
) -> Array2<f64> {
  let propagated = if profile.nrows() == 1 {
    let scaled = profile.row(0).dot(into_eigenbasis) * exp_lt.row(0);
    scaled.dot(out_of_eigenbasis).insert_axis(Axis(0))
  } else {
    let scaled = profile.dot(into_eigenbasis) * exp_lt;
    scaled.dot(out_of_eigenbasis)
  };
  clamp_min(&propagated, 0.0)
}

#[expect(
  clippy::needless_pass_by_value,
  reason = "array views are Copy; clippy misses the Copy impl of ndarray 0.17 views"
)]
fn eig_single_site(
  W: &Array2<f64>,
  pi: ArrayView1<'_, f64>,
) -> Result<(Array1<f64>, Array2<f64>, Array2<f64>), Report> {
  assert!(abs(W.diag().sum()) < 1e-10);

  let sqrt_pi: Array1<f64> = pi.mapv(f64::sqrt);
  let mut sym_Q: Array2<f64> = W * outer(&sqrt_pi, &sqrt_pi)?;

  let diag = -W.dot(&pi);
  sym_Q.diag_mut().assign(&diag);

  let (eigvals, eigvecs) = sym_Q.eigh(Lower)?;
  let eigvals = rate_matrix_eigenvalues(eigvals);

  let tmp_v: Array2<f64> = eigvecs.t().to_owned() * sqrt_pi.to_owned();
  let one_norm: Array1<f64> = tmp_v.mapv(f64::abs).sum_axis(Axis(1));

  let v = tmp_v.t().to_owned() / &one_norm;
  let v_inv = (eigvecs * one_norm).t().to_owned() / sqrt_pi;

  Ok((eigvals, v, v_inv))
}

fn rate_matrix_eigenvalues(eigvals: Array1<f64>) -> Array1<f64> {
  let scale = eigvals.iter().fold(0.0_f64, |max, value| max.max(value.abs()));
  let roundoff = eigvals.len().to_f64_exact() * f64::EPSILON * scale;
  eigvals.mapv_into(|value| if value > -roundoff { 0.0 } else { value })
}
