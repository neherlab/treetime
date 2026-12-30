use crate::alphabet::alphabet::Alphabet;
use crate::gtr::gtr::GTR;
use crate::partition::optimize;
use crate::partition::storage::composition_index::CompositionIndex;
use crate::partition::storage::dense::{DenseEdgeBackward, DenseEdgeForward};
use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs};
use eyre::Report;
use itertools::Either;
use ndarray::{Array1, ArrayView1};
use treetime_graph::node::GraphNodeKey;

pub enum OptimizationContribution {
  Dense(optimize::dense::PartitionContribution),
  Sparse(optimize::sparse::PartitionContribution),
}

impl OptimizationContribution {
  pub(crate) fn from_dense(
    gtr: &GTR,
    backward: &DenseEdgeBackward,
    forward: &DenseEdgeForward,
  ) -> Result<Self, Report> {
    let contribution = optimize::dense::get_coefficients(&backward.msg_to_parent, &forward.msg_to_child, gtr);
    Ok(OptimizationContribution::Dense(contribution))
  }

  #[expect(clippy::too_many_arguments, reason = "forwards sparse edge inputs and composition index")]
  pub(crate) fn from_sparse(
    gtr: &GTR,
    composition: &CompositionIndex,
    alphabet: &Alphabet,
    length: usize,
    parent: GraphNodeKey,
    child: GraphNodeKey,
    backward: &SparseEdgeBackward,
    forward: &SparseEdgeForward,
    edge_obs: &SparseEdgeObs,
  ) -> Result<Self, Report> {
    let contribution = optimize::sparse::get_coefficients(
      gtr,
      composition,
      alphabet,
      length,
      parent,
      child,
      backward,
      forward,
      edge_obs,
    )?;
    Ok(OptimizationContribution::Sparse(contribution))
  }

  fn sites(&self) -> impl Iterator<Item = (f64, ArrayView1<'_, f64>)> {
    match self {
      OptimizationContribution::Dense(contribution) => {
        Either::Left(contribution.coefficients.outer_iter().map(|row| (1.0, row)))
      },
      OptimizationContribution::Sparse(contribution) => Either::Right(
        contribution
          .site_contributions
          .iter()
          .map(|sc| (sc.multiplicity, sc.coefficients.view())),
      ),
    }
  }

  pub(crate) fn all_sites_valid_at_zero(&self) -> bool {
    self.sites().all(|(_, coefficients)| {
      let site_lh = coefficients.sum();
      site_lh > 0.0 && site_lh.is_finite()
    })
  }

  fn rate_eigvals(&self) -> &Array1<f64> {
    match self {
      OptimizationContribution::Dense(contribution) => &contribution.rate_eigvals,
      OptimizationContribution::Sparse(contribution) => &contribution.rate_eigvals,
    }
  }

  pub(crate) fn certified_decay_rate(&self) -> Option<f64> {
    match self {
      OptimizationContribution::Dense(contribution) => contribution.certified_decay_rate,
      OptimizationContribution::Sparse(contribution) => contribution.certified_decay_rate,
    }
  }

  pub(crate) fn zero_branch_length_derivative(&self) -> f64 {
    debug_assert!(
      self.all_sites_valid_at_zero(),
      "zero_branch_length_derivative called without verifying all_sites_valid_at_zero"
    );
    let rate_eigvals = self.rate_eigvals();
    self
      .sites()
      .map(|(multiplicity, coefficients)| multiplicity * coefficients.dot(rate_eigvals) / coefficients.sum())
      .sum()
  }
}
