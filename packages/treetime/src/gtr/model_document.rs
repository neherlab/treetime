use crate::alphabet::alphabet::{Alphabet, AlphabetName};
use crate::gtr::gamma::{GammaRates, NO_RATE_VARIATION};
use crate::gtr::get_gtr::{
  AlignmentModel, BranchLengthUnit, ClockOutput, GammaOutput, GivenModel, GtrModel, GtrModelName, ModelEntry,
  ModelOutput, SequenceModel,
};
use crate::gtr::gtr::GTR;
use crate::gtr::partition_model::PartitionModel;
use crate::partition::resolve::{
  AlignmentLabel, AlignmentRules, PartitionLayout, PartitionPlan, RuleResolution, RunDefaults, resolve_rules,
};
use crate::partition::rules::{RuleName, RuleSelection, RuleSpec};
use crate::partition::share::{ShareGroup, document_share_groups};
use crate::partition::sites::SiteRange;
use crate::{make_error, make_internal_report};
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use ndarray::Array2;
use std::collections::BTreeSet;
use std::num::NonZeroUsize;
use treetime_graph::key_map::EdgeMap;
use treetime_utils::fmt::string::counted;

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
  let share_groups = document_share_groups(&shared_params.unwrap_or_default(), models.len())?;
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
    share_groups,
    alignments,
    partitions,
  })
}

#[derive(Clone, Debug, PartialEq)]
pub struct DocumentModels {
  pub branch_length_unit: BranchLengthUnit,
  pub clock: Option<ClockOutput>,
  pub share_groups: Vec<ShareGroup>,
  pub alignments: Vec<AlignmentModel>,
  pub partitions: Vec<DocumentPartition>,
}

impl DocumentModels {
  pub fn partition_plans(
    &self,
    alignments: &[AlignmentLabel],
    lengths: &[usize],
    alphabet: Option<AlphabetName>,
  ) -> Result<DocumentPlans, Report> {
    self.check_alignments(lengths)?;
    let members = (1..=lengths.len())
      .map(|alignment| {
        self
          .partitions
          .iter()
          .positions(|partition| partition.alignment == alignment)
          .collect_vec()
      })
      .collect_vec();
    let rules: Vec<Option<Vec<RuleSpec>>> = izip!(&members, lengths)
      .map(|(indices, &length)| self.alignment_rules(indices, length))
      .try_collect()?;
    let items = izip!(alignments, lengths, &rules)
      .map(|(alignment, &length, rules)| AlignmentRules {
        alignment: alignment.clone(),
        length,
        coding: None,
        rules: rules.as_deref(),
      })
      .collect_vec();
    let RuleResolution { partitions, .. } = resolve_rules(
      &items,
      &RunDefaults {
        model: GtrModel::Infer,
        gamma_categories: NO_RATE_VARIATION,
        alphabet,
      },
    )
    .wrap_err("The site ranges of the model document do not fit the --alignment files")?;
    let (plans, sources): (Vec<PartitionPlan>, Vec<usize>) = partitions
      .into_iter()
      .map(|plan| {
        let rule = plan.layout.origin.rule.as_ref().map_or(0, |rule| rule.number - 1);
        let source = members[plan.layout.alignment - 1][rule];
        (plan, source)
      })
      .sorted_by_key(|(_, source)| *source)
      .unzip();
    let plans = izip!(1.., plans, &sources)
      .map(|(number, plan, &source)| {
        let partition = &self.partitions[source];
        let categories = partition.model.categories();
        let gamma_categories = NonZeroUsize::new(categories).ok_or_else(|| {
          make_internal_report!("Partition {} has {categories} gamma rate categories", partition.number)
        })?;
        Ok(PartitionPlan {
          layout: PartitionLayout {
            number,
            name: partition.name.clone(),
            ..plan.layout
          },
          model: partition.given_model(),
          gamma_categories,
        })
      })
      .collect::<Result<_, Report>>()?;
    let share_groups = self
      .share_groups
      .iter()
      .map(|group| {
        let members = group
          .members
          .iter()
          .map(|member| {
            sources.iter().position(|source| source == member).ok_or_else(|| {
              make_internal_report!(
                "Partition {} of the model document has no partition in the run",
                member + 1
              )
            })
          })
          .collect::<Result<Vec<_>, Report>>()?;
        Ok(ShareGroup {
          members: members.into_iter().sorted().collect(),
          ..group.clone()
        })
      })
      .collect::<Result<_, Report>>()?;
    Ok(DocumentPlans { plans, share_groups })
  }

  pub fn tree_branch_lengths(
    &self,
    tree_unit: BranchLengthUnit,
    lengths: &EdgeMap<Option<f64>>,
  ) -> Result<EdgeMap<Option<f64>>, Report> {
    let document_unit = self.branch_length_unit;
    match (tree_unit, document_unit, self.clock) {
      (tree_unit, document_unit, _) if tree_unit == document_unit => Ok(lengths.clone()),
      (BranchLengthUnit::Years, BranchLengthUnit::SubstitutionsPerSite, Some(ClockOutput { relaxed: true, .. })) => {
        make_error!(
          "The model document comes from a run with a relaxed clock, whose branches have rate multipliers that the \
         document does not hold, so its clock rate does not convert a tree in years into substitutions per site: use \
         the divergence tree of that run (`--output-divergence-tree-nwk`) with --branch-length-unit \
         substitutions-per-site"
        )
      },
      (BranchLengthUnit::Years, BranchLengthUnit::SubstitutionsPerSite, Some(ClockOutput { rate, relaxed: false })) => {
        Ok(
          lengths
            .iter()
            .map(|(key, length)| (key, length.map(|length| length.max(0.0) * rate)))
            .collect(),
        )
      },
      (tree_unit, document_unit, _) => make_error!(
        "The tree is in {tree_unit} (--branch-length-unit), but the model document applies its rates `mu` per unit of \
         {document_unit}: --model-file converts only a tree in years into substitutions per site, with the clock rate \
         of a model document from timetree"
      ),
    }
  }

  fn check_alignments(&self, lengths: &[usize]) -> Result<(), Report> {
    if lengths.len() != self.alignments.len() {
      return make_error!(
        "The model document describes {}, but the run has {}: give the alignments of the run that wrote the \
         document, in the same order",
        counted(self.alignments.len(), "alignment"),
        counted(lengths.len(), "--alignment file")
      );
    }
    match izip!(&self.alignments, lengths).find(|(alignment, length)| alignment.sites != **length) {
      Some((alignment, length)) => make_error!(
        "--alignment file {} has {}, but the model document describes alignment {} ('{}') with {}",
        alignment.alignment,
        counted(*length, "site"),
        alignment.alignment,
        alignment.path.display(),
        counted(alignment.sites, "site")
      ),
      None => Ok(()),
    }
  }
  fn alignment_rules(&self, indices: &[usize], length: usize) -> Result<Option<Vec<RuleSpec>>, Report> {
    if let [index] = indices
      && self.partitions[*index].covers(length)
    {
      return Ok(None);
    }
    indices
      .iter()
      .map(|&index| self.partitions[index].rule())
      .try_collect()
      .map(Some)
  }
}

#[derive(Clone, Debug, PartialEq)]
pub struct DocumentPlans {
  pub plans: Vec<PartitionPlan>,
  pub share_groups: Vec<ShareGroup>,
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

#[derive(Clone, Debug, PartialEq)]
pub struct DocumentPartition {
  pub number: usize,
  pub name: Option<String>,
  pub alignment: usize,
  pub site_ranges: Vec<SiteRange>,
  pub model_name: GtrModelName,
  pub model: PartitionModel,
}

impl DocumentPartition {
  fn given_model(&self) -> GtrModel {
    GtrModel::Given(Box::new(GivenModel {
      name: self.model_name,
      model: self.model.clone(),
    }))
  }

  fn covers(&self, length: usize) -> bool {
    let columns = self
      .site_ranges
      .iter()
      .flat_map(|range| range.columns())
      .collect::<BTreeSet<_>>();
    columns.len() == length && columns.last().is_none_or(|&last| last < length)
  }

  fn rule(&self) -> Result<RuleSpec, Report> {
    let name = self
      .name
      .as_deref()
      .map(|name| RuleName::try_from(bare_name(name).to_owned()))
      .transpose()
      .wrap_err_with(|| format!("In partition {} of the model document", self.number))?;
    Ok(RuleSpec {
      name,
      selection: RuleSelection::Sites(self.site_ranges.clone()),
      model: None,
      gamma_categories: None,
    })
  }
}

fn bare_name(full_name: &str) -> &str {
  full_name.rsplit_once('/').map_or(full_name, |(_, name)| name)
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
