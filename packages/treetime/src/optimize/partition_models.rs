use crate::gtr::get_gtr::GtrModelName;
use crate::gtr::gtr::Mu;
use crate::gtr::infer_gtr::common::{GtrSharing, InferGtrOptions, InferGtrResult, infer_gtr_group};
use crate::gtr::refinement::build_gtr_from_inference;
use crate::gtr::shared_params::SharedParams;
use crate::optimize::partition_rates::{PartitionRates, normalize_partition_rates, step_partition_rates};
use crate::partition::set::PartitionSet;
use crate::progress::LogSink;
use crate::progress_info;
use eyre::Report;
use itertools::{Itertools, izip};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_utils::make_internal_error;

const MODEL_UPDATE_FIT_MAX_ITER: usize = 1000;

pub(crate) fn update_partition_models(
  partitions: PartitionSet,
  graph: &Graph,
  clock_lengths: &EdgeMap<f64>,
  update: &ModelUpdate,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let partitions = fit_inferred_models(partitions, graph, clock_lengths, update, log)?;
  let mut partitions = step_partition_rates(graph, partitions, update.rates, clock_lengths, log)?;
  if update.rates.estimates(&partitions)
    && let Some(mean) = normalize_partition_rates(&mut partitions)?
  {
    progress_info!(
      log,
      "Model update: relative rates {} after division by their site-weighted mean {mean:.6}",
      partitions.rates().iter().map(|rate| format!("{rate:.6}")).join(", ")
    );
  }
  Ok(partitions.marginal_update(graph, clock_lengths)?.0)
}

fn fit_inferred_models(
  mut partitions: PartitionSet,
  graph: &Graph,
  clock_lengths: &EdgeMap<f64>,
  update: &ModelUpdate,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  if update.model_names.len() != partitions.len() {
    return make_internal_error!(
      "The model update has {} model names for {} partitions",
      update.model_names.len(),
      partitions.len()
    );
  }
  let inferred = update
    .model_names
    .iter()
    .positions(|name| matches!(name, GtrModelName::Infer))
    .collect_vec();
  if inferred.is_empty() {
    return Ok(partitions);
  }
  let counts = partitions.transition_counts(&inferred, graph, clock_lengths)?;
  let counts = counts.iter().collect_vec();
  let options = InferGtrOptions {
    max_iter: MODEL_UPDATE_FIT_MAX_ITER,
    ..InferGtrOptions::default()
  };
  let results = if inferred.len() >= 2 && update.shared.shares_rate_matrix() {
    let sharing = GtrSharing {
      exchange_rates: update.shared.exchange_rates,
      frequencies: update.shared.frequencies,
    };
    infer_gtr_group(&counts, sharing, &options, log)?
  } else {
    counts
      .iter()
      .map(|&counts| infer_gtr_group(&[counts], GtrSharing::default(), &options, log))
      .flatten_ok()
      .collect::<Result<Vec<_>, Report>>()?
  };
  let current = partitions
    .iter()
    .map(|partition| (partition.gtr().mu(), partition.gtr().pi().len()))
    .collect_vec();
  let gtrs = izip!(&inferred, results)
    .map(|(&index, result)| {
      let (mu, n_states) = current[index];
      let result = InferGtrResult {
        mu: Mu::Normalized(mu),
        ..result
      };
      Ok((index, build_gtr_from_inference(n_states, &result)?))
    })
    .collect::<Result<Vec<_>, Report>>()?;
  partitions.set_gtrs(gtrs)?;
  Ok(partitions)
}

#[derive(Clone, Debug, Default)]
pub(crate) struct ModelUpdate {
  pub(crate) shared: SharedParams,
  pub(crate) model_names: Vec<GtrModelName>,
  pub(crate) rates: PartitionRates,
}
