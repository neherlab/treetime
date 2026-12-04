use crate::alphabet::alphabet::Alphabet;
use crate::gtr::gamma::GammaRates;
use crate::gtr::get_gtr::{
  AlignmentModel, BranchLengthUnit, ClockOutput, GammaOutput, GtrModelName, ModelEntry, ModelOutput, SequenceModel,
};
use crate::gtr::gtr::GTR;
use crate::gtr::partition_model::PartitionModel;
use crate::gtr::shared_params::SharedParams;
use crate::make_error;
use crate::partition::sites::SiteRange;
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use ndarray::Array2;
use std::collections::BTreeSet;

pub fn read_model_document(document: ModelOutput, alphabet: &Alphabet) -> Result<DocumentModels, Report> {
  let ModelOutput {
    branch_length_unit,
    clock,
    alignments,
    models,
    shared_params,
  } = document;
  let Some(branch_length_unit) = branch_length_unit else {
    return make_error!(
      "The model document has no `branch_length_unit`: --model-file needs the unit of branch length in which the rates `mu` apply"
    );
  };
  check_clock(clock.as_ref())?;
  check_alignment_numbers(&alignments)?;
  let models = sequence_models(models)?;
  check_partitions(&models, &alignments)?;
  let partitions = models
    .into_iter()
    .map(|model| {
      let number = model.partition;
      document_partition(model, alphabet).wrap_err_with(|| format!("In partition {number} of the model document"))
    })
    .try_collect()?;
  Ok(DocumentModels {
    branch_length_unit,
    clock,
    shared: SharedParams::from_params(shared_params.unwrap_or_default()),
    alignments,
    partitions,
  })
}

#[derive(Clone, Debug)]
pub struct DocumentModels {
  pub branch_length_unit: BranchLengthUnit,
  pub clock: Option<ClockOutput>,
  pub shared: SharedParams,
  pub alignments: Vec<AlignmentModel>,
  pub partitions: Vec<DocumentPartition>,
}

#[derive(Clone, Debug)]
pub struct DocumentPartition {
  pub number: usize,
  pub name: Option<String>,
  pub alignment: usize,
  pub site_ranges: Vec<SiteRange>,
  pub model_name: GtrModelName,
  pub model: PartitionModel,
}

fn check_clock(clock: Option<&ClockOutput>) -> Result<(), Report> {
  match clock {
    Some(clock) if !(clock.rate.is_finite() && clock.rate > 0.0) => make_error!(
      "The `clock.rate` of the model document must be finite and positive, got {}",
      clock.rate
    ),
    Some(_) | None => Ok(()),
  }
}

fn check_alignment_numbers(alignments: &[AlignmentModel]) -> Result<(), Report> {
  match alignments
    .iter()
    .zip(1..)
    .find(|(alignment, expected)| alignment.alignment != *expected)
  {
    Some((alignment, expected)) => make_error!(
      "The `alignments` of the model document must be numbered 1, 2, ... in order: entry {expected} has the number {}",
      alignment.alignment
    ),
    None => Ok(()),
  }
}

fn sequence_models(models: Vec<ModelEntry>) -> Result<Vec<SequenceModel>, Report> {
  let models = models
    .into_iter()
    .map(|entry| match entry {
      ModelEntry::Sequence(model) => Ok(model),
      ModelEntry::Trait(model) => make_error!(
        "The model document holds a trait model (attribute '{}'); --model-file reads sequence models",
        model.attribute
      ),
    })
    .collect::<Result<Vec<_>, Report>>()?;
  if models.is_empty() {
    return make_error!("The model document has no sequence model");
  }
  Ok(models)
}

fn check_partitions(models: &[SequenceModel], alignments: &[AlignmentModel]) -> Result<(), Report> {
  for (model, expected) in models.iter().zip(1..) {
    let number = model.partition;
    if number != expected {
      return make_error!(
        "The partitions of the model document must be numbered 1, 2, ... in document order: entry {expected} has the partition number {number}"
      );
    }
    if !alignments
      .iter()
      .any(|alignment| alignment.alignment == model.alignment)
    {
      return make_error!(
        "Partition {number} of the model document names alignment {}, which its `alignments` do not list",
        model.alignment
      );
    }
    let columns = model
      .site_ranges
      .iter()
      .flat_map(|range| range.columns())
      .collect::<BTreeSet<_>>();
    if columns.len() != model.sites {
      return make_error!(
        "Partition {number} of the model document has `sites` = {}, but its `site_ranges` cover {} sites",
        model.sites,
        columns.len()
      );
    }
  }
  Ok(())
}

fn document_partition(model: SequenceModel, alphabet: &Alphabet) -> Result<DocumentPartition, Report> {
  let SequenceModel {
    partition,
    name,
    alignment,
    site_ranges,
    states,
    model,
    gamma,
    ..
  } = model;
  check_states(&states, model.n_states, alphabet)?;
  check_exchange_rates(&model.w)?;
  let gtr = GTR::from_normalized(model.n_states, model.mu, model.w, model.pi)?;
  let gamma = gamma_rates(gamma)?;
  Ok(DocumentPartition {
    number: partition,
    name,
    alignment,
    site_ranges,
    model_name: model.model_name,
    model: PartitionModel::new(gtr, gamma),
  })
}

fn check_states(states: &[String], n_states: usize, alphabet: &Alphabet) -> Result<(), Report> {
  let expected = (0..alphabet.n_canonical())
    .map(|index| alphabet.char(index).to_string())
    .collect_vec();
  if states != expected {
    return make_error!(
      "The `states` [{}] differ from the states of the {} alphabet [{}], in order",
      states.join(", "),
      alphabet.name(),
      expected.join(", ")
    );
  }
  if n_states != states.len() {
    return make_error!("`n_states` is {n_states}, but `states` lists {} states", states.len());
  }
  Ok(())
}

#[expect(
  clippy::float_cmp,
  reason = "a stored W reads back unchanged only when it is exactly symmetric with an exactly zero diagonal"
)]
fn check_exchange_rates(w: &Array2<f64>) -> Result<(), Report> {
  if !w.is_square() {
    return make_error!(
      "`W` must be a square matrix, got {} rows of {} entries",
      w.nrows(),
      w.ncols()
    );
  }
  if let Some(((i, j), value)) = w
    .indexed_iter()
    .find(|&(_, &value)| !(value.is_finite() && value >= 0.0))
  {
    return make_error!("`W` must hold finite non-negative entries, got W[{i}][{j}] = {value}");
  }
  if let Some((i, value)) = w.diag().iter().enumerate().find(|&(_, &value)| value != 0.0) {
    return make_error!("`W` must have a zero diagonal, got W[{i}][{i}] = {value}");
  }
  if let Some(((i, j), value)) = w.indexed_iter().find(|&((i, j), &value)| value != w[[j, i]]) {
    return make_error!(
      "`W` must be symmetric, got W[{i}][{j}] = {value} and W[{j}][{i}] = {}",
      w[[j, i]]
    );
  }
  Ok(())
}

fn gamma_rates(gamma: Option<GammaOutput>) -> Result<GammaRates, Report> {
  let Some(GammaOutput {
    categories,
    shape,
    rates,
  }) = gamma
  else {
    return Ok(GammaRates::default());
  };
  if categories < 2 {
    return make_error!(
      "A `gamma` entry needs at least 2 categories, got {categories}; a partition without rate variation has no `gamma` entry"
    );
  }
  let expected = GammaRates::new(categories, shape).wrap_err("In the `gamma` entry")?;
  let same_rates = rates.len() == expected.rates().len()
    && izip!(&rates, expected.rates()).all(|(stored, computed)| stored.to_bits() == computed.to_bits());
  if !same_rates {
    return make_error!(
      "The `gamma.rates` [{}] differ from the rates [{}] of {categories} categories with shape {shape}",
      rates.iter().join(", "),
      expected.rates().iter().join(", ")
    );
  }
  Ok(expected)
}
