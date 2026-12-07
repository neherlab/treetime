use deser::Serialize;
use schemars::JsonSchema;
use std::path::PathBuf;
use treetime::gtr::get_gtr::{
  AlignmentModel, GammaOutput, GtrModelName, GtrOutput, ModelEntry, ModelOutput, SequenceModel, ShareGroupOutput,
  TraitModel,
};
use treetime::gtr::shared_params::SharedParam;
use treetime_schema::skip_serializing_optionals;

pub fn run_models(gtr: Option<&ModelOutput>) -> RunModels {
  gtr.map_or_else(RunModels::default, |gtr| {
    let shared_params = gtr.shared_params.clone().unwrap_or_default();
    RunModels {
      alignments: gtr.alignments.iter().map(AlignmentSummary::from_model).collect(),
      models: gtr
        .models
        .iter()
        .map(|entry| RunModel::from_entry(entry, &gtr.alignments, &shared_params))
        .collect(),
      shared_params,
    }
  })
}

/// The substitution models of a run, from its model document.
#[derive(Clone, Debug, Default, PartialEq, JsonSchema, Serialize)]
pub struct RunModels {
  /// Alignment files of the run, in the order of the `--alignment` list; empty for runs without alignments.
  pub alignments: Vec<AlignmentSummary>,
  /// Models in the order of the model document: one per partition, or one per trait.
  pub models: Vec<RunModel>,
  /// Share groups of the run: the partitions that share model parameters; empty when they share none.
  pub shared_params: Vec<ShareGroupOutput>,
}

/// One alignment file of a run.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct AlignmentSummary {
  /// Alignment number: the position of the file in the `--alignment` list, starting at 1.
  pub alignment: usize,
  /// Path of the alignment file.
  pub path: PathBuf,
  /// Number of sites of the alignment file.
  pub sites: usize,
  /// Rate of insertion and deletion events per unit of branch length in this file; absent when the run has no indel term.
  pub indel_rate: Option<f64>,
}

impl AlignmentSummary {
  fn from_model(model: &AlignmentModel) -> Self {
    Self {
      alignment: model.alignment,
      path: model.path.clone(),
      sites: model.sites,
      indel_rate: model.indel_rate,
    }
  }
}

/// A substitution model of a run, from its model document.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[schemars(tag = "kind", rename_all = "kebab-case")]
#[deser(tag = "kind", rename_all = "kebab-case")]
pub enum RunModel {
  /// Model of one partition: a set of sites of one alignment file.
  Sequence(SequenceModelSummary),
  /// Model of the states of one discrete trait.
  Trait(TraitModelSummary),
}

impl RunModel {
  fn from_entry(entry: &ModelEntry, alignments: &[AlignmentModel], shared_params: &[ShareGroupOutput]) -> Self {
    match entry {
      ModelEntry::Sequence(model) => Self::Sequence(SequenceModelSummary::from_model(model, alignments, shared_params)),
      ModelEntry::Trait(model) => Self::Trait(TraitModelSummary::from_model(model)),
    }
  }
}

/// The substitution model fitted to one partition.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct SequenceModelSummary {
  /// Partition number, starting at 1, in the order of the model document.
  pub partition: usize,
  /// Name of the partition entry; absent for partitions without a name.
  pub name: Option<String>,
  /// Number of the alignment file of the partition.
  pub alignment: usize,
  /// Path of the alignment file of the partition; absent when the model document does not list the file.
  pub path: Option<PathBuf>,
  /// Number of sites of the partition.
  pub sites: usize,
  /// Name of the model, as `--model` writes it.
  pub model: GtrModelName,
  /// Overall substitution rate.
  pub mu: f64,
  /// Characters of the states in the order of the rows and columns of `W` and the entries of `pi` in the model document.
  pub states: Vec<String>,
  /// Equilibrium frequencies of the states, in the order of `states`.
  pub pi: Vec<f64>,
  /// Substitution rates between the states per unit of branch length: `rates[a][b]` is the rate from state `a` to
  /// state `b`, `mu * pi[b] * W[a][b]`, with zeros on the diagonal.
  pub rates: Vec<Vec<f64>>,
  /// Discrete gamma rate variation across the sites of the partition; absent for runs without `--gamma-categories`.
  pub gamma: Option<GammaOutput>,
  /// Number of the share group of the partition in `shared_params` of the run, starting at 1; absent for a partition
  /// in no share group.
  pub share_group: Option<usize>,
  /// Parameters that the partition shares with the other members of its share group; empty for a partition in no
  /// share group.
  pub shared_params: Vec<SharedParam>,
}

impl SequenceModelSummary {
  fn from_model(model: &SequenceModel, alignments: &[AlignmentModel], shared_params: &[ShareGroupOutput]) -> Self {
    let group = shared_params
      .iter()
      .zip(1..)
      .find(|(group, _)| group.partitions.contains(&model.partition));
    Self {
      partition: model.partition,
      name: model.name.clone(),
      alignment: model.alignment,
      path: alignments
        .iter()
        .find(|alignment| alignment.alignment == model.alignment)
        .map(|alignment| alignment.path.clone()),
      sites: model.sites,
      model: model.model.model_name(),
      mu: model.model.mu(),
      states: model.states.clone(),
      pi: model.model.pi().to_vec(),
      rates: substitution_rates(&model.model),
      gamma: model.gamma.clone(),
      share_group: group.map(|(_, number)| number),
      shared_params: group.map_or_else(Vec::new, |(group, _)| group.params.clone()),
    }
  }
}

/// The substitution model fitted to the states of one discrete trait.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
pub struct TraitModelSummary {
  /// Metadata column of the trait.
  pub attribute: String,
  /// Name of the model, as `--model` writes it.
  pub model: GtrModelName,
  /// Overall substitution rate.
  pub mu: f64,
  /// Trait states in the order of the rows and columns of `W` and the entries of `pi` in the model document.
  pub states: Vec<String>,
  /// Equilibrium frequencies of the states, in the order of `states`.
  pub pi: Vec<f64>,
  /// Substitution rates between the states per unit of branch length: `rates[a][b]` is the rate from state `a` to
  /// state `b`, `mu * pi[b] * W[a][b]`, with zeros on the diagonal.
  pub rates: Vec<Vec<f64>>,
}

impl TraitModelSummary {
  fn from_model(model: &TraitModel) -> Self {
    Self {
      attribute: model.attribute.clone(),
      model: model.model.model_name(),
      mu: model.model.mu(),
      states: model.states.clone(),
      pi: model.model.pi().to_vec(),
      rates: substitution_rates(&model.model),
    }
  }
}

fn substitution_rates(model: &GtrOutput) -> Vec<Vec<f64>> {
  let pi = model.pi();
  let w = model.w();
  (0..pi.len())
    .map(|from| {
      (0..pi.len())
        .map(|to| {
          if from == to {
            0.0
          } else {
            model.mu() * pi[to] * w[[from, to]]
          }
        })
        .collect()
    })
    .collect()
}
