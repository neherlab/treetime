use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::gtr::refinement::RateRangeEdge;
use crate::optimize::indel::EdgeIndels;
use crate::partition::set::PartitionSet;
use crate::progress::LogSink;
use eyre::Report;
use itertools::Itertools;
use log::debug;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_utils::cast::ToF64Exact;

pub(crate) fn update_partition_rates(
  graph: &Graph,
  partitions: PartitionSet,
  mode: PartitionRates,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  indels: Option<&mut EdgeIndels>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let mut partitions = step_partition_rates(
    graph,
    partitions,
    mode,
    &branch_lengths_or_zero(branch_lengths),
    cancel,
    log,
  )?;
  if !mode.estimates(&partitions) {
    return Ok(partitions);
  }
  if let Some(mean) = normalize_partition_rates(&mut partitions)? {
    scale_to_rate_mean(mean, branch_lengths, indels);
  }
  debug!(
    "Relative rates of the alignments: {}",
    partitions.rates().iter().map(|rate| format!("{rate:.6}")).join(", ")
  );
  Ok(partitions)
}

pub(crate) fn step_partition_rates(
  graph: &Graph,
  partitions: PartitionSet,
  mode: PartitionRates,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let partitions = if mode.estimates(&partitions) {
    partitions.estimate_rates(graph, branch_lengths, RateRangeEdge::LowerCostEnd, cancel, log)?
  } else {
    partitions
  };
  partitions.estimate_gamma_shapes(graph, branch_lengths, cancel, log)
}

pub(crate) fn fix_equal_rates(
  graph: &Graph,
  partitions: PartitionSet,
  mode: PartitionRates,
  branch_lengths: &EdgeMap<Option<f64>>,
  cancel: &dyn Cancel,
) -> Result<PartitionSet, Report> {
  let equal_rates = vec![1.0; partitions.len()];
  if !mode.fixes_equal(&partitions) || partitions.rates() == equal_rates {
    return Ok(partitions);
  }
  let mut partitions = partitions;
  partitions.set_rates(&equal_rates)?;
  Ok(
    partitions
      .marginal_update(graph, &branch_lengths_or_zero(branch_lengths), cancel)?
      .0,
  )
}

#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub enum PartitionRates {
  #[default]
  Estimate,
  Equal,
}

impl PartitionRates {
  pub(crate) fn estimates(self, partitions: &PartitionSet) -> bool {
    self == Self::Estimate && partitions.len() > 1
  }

  fn fixes_equal(self, partitions: &PartitionSet) -> bool {
    self == Self::Equal && partitions.len() > 1
  }
}

pub(crate) fn normalize_partition_rates(partitions: &mut PartitionSet) -> Result<Option<f64>, Report> {
  scale_rates_to_unit_mean(&mut partitions.lengths_and_gtrs_mut())
}

pub(crate) fn scale_to_rate_mean(
  mean: f64,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  indels: Option<&mut EdgeIndels>,
) {
  for value in branch_lengths.values_mut().flatten() {
    *value *= mean;
  }
  if let Some(indels) = indels {
    indels.divide_rates(mean);
  }
}

pub(crate) fn scale_rates_to_unit_mean(partitions: &mut [(usize, &mut GTR)]) -> Result<Option<f64>, Report> {
  let total_length: usize = partitions.iter().map(|(length, _)| *length).sum();

  if total_length == 0 {
    return Ok(None);
  }

  let weighted_rate: f64 = partitions
    .iter()
    .map(|(length, gtr)| length.to_f64_exact() * gtr.mu())
    .sum();

  let total_average = weighted_rate / total_length.to_f64_exact();

  if total_average == 0.0 {
    return Ok(None);
  }

  for (_, gtr) in partitions.iter_mut() {
    gtr.set_mu(gtr.mu() / total_average)?;
  }
  Ok(Some(total_average))
}
