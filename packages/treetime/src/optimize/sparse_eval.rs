use crate::optimize::eval::evaluate_site_contributions;
use crate::optimize::likelihood::OptimizationMetrics;
use crate::partition::optimize;
use eyre::Report;
use std::iter::once;

pub(crate) fn evaluate_sparse_contribution(
  contribution: &optimize::sparse::PartitionContribution,
  branch_length: f64,
  compute_derivatives: bool,
) -> Result<OptimizationMetrics, Report> {
  evaluate_site_contributions(
    once(contribution.sites()),
    &contribution.rate_eigvals,
    branch_length,
    compute_derivatives,
  )
}
