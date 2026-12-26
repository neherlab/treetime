use crate::optimize::eval::evaluate_site_contributions;
use crate::optimize::likelihood::OptimizationMetrics;
use crate::partition::optimize;
use eyre::Report;

pub(crate) fn evaluate_dense_contribution(
  contribution: &optimize::dense::PartitionContribution,
  branch_length: f64,
  compute_derivatives: bool,
) -> Result<OptimizationMetrics, Report> {
  evaluate_site_contributions(
    contribution.blocks(),
    &contribution.rate_eigvals,
    branch_length,
    compute_derivatives,
  )
}
