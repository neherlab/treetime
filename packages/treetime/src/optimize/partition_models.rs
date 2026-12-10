use crate::cancel::Cancel;
use crate::gtr::get_gtr::GtrModelName;
use crate::gtr::gtr::Mu;
use crate::gtr::infer_gtr::common::{InferGtrOptions, InferGtrResult};
use crate::gtr::refinement::build_gtr_from_inference;
use crate::optimize::constrained_rates::fit_rates_at_unit_mean;
use crate::optimize::partition_rates::PartitionRates;
use crate::partition::set::PartitionSet;
use crate::partition::share::{ShareGroup, infer_gtr_in_groups};
use crate::progress::LogSink;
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
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let partitions = fit_inferred_models(partitions, graph, clock_lengths, update, log)?;
  let partitions = partitions.estimate_gamma_shapes(graph, clock_lengths, cancel, log)?;
  let partitions = if update.rates.estimates(&partitions) {
    fit_rates_at_unit_mean(graph, partitions, clock_lengths, cancel, log)?
  } else {
    partitions
  };
  Ok(partitions.marginal_update(graph, clock_lengths, cancel)?.0)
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
  let counts = izip!(&inferred, &counts)
    .map(|(&index, counts)| (index, counts))
    .collect_vec();
  let options = InferGtrOptions {
    max_iter: MODEL_UPDATE_FIT_MAX_ITER,
    ..InferGtrOptions::default()
  };
  let results = infer_gtr_in_groups(&counts, &update.share_groups, &options, log)?;
  let current = partitions
    .iter()
    .map(|partition| (partition.gtr().mu(), partition.gtr().pi().len()))
    .collect_vec();
  let gtrs = results
    .into_iter()
    .map(|(index, result)| {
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
  pub(crate) share_groups: Vec<ShareGroup>,
  pub(crate) model_names: Vec<GtrModelName>,
  pub(crate) rates: PartitionRates,
}
