use crate::build::library_params::input::{LIBRARY_COUNT_MAX, LibraryInput, check_count};
use crate::build::library_params::model::{DnaSubstitution, RateCategories, SiteRates};
use crate::build::params::{InvalidBuildParam, check_above, check_max};
use crate::build::resolve::ParamArgs;
use crate::o;
use deser::{Deserialize, Serialize};
use itertools::{Itertools, chain};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use strum_macros::VariantNames;
use treetime_schema::skip_serializing_optionals;

pub const IQTREE_INITIAL_TREES_MIN: usize = 1;
pub const IQTREE_ITERATIONS_MIN: usize = 1;
pub const IQTREE_MODEL_EPSILON_MAX: f64 = 1.0;

/// Parameters of the `iqtree` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct IqtreeArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<IqtreePreset>,
  /// Substitution model and rate variation across sites.
  pub model: Option<IqtreeModel>,
  /// Number of parsimony trees that start the search (IQ-TREE `-ninit`).
  #[schemars(range(min = IQTREE_INITIAL_TREES_MIN, max = LIBRARY_COUNT_MAX))]
  pub initial_trees: Option<usize>,
  /// When the search stops.
  pub stop: Option<IqtreeStop>,
  /// Gain in log-likelihood below which IQ-TREE stops optimizing the model parameters (IQ-TREE `--epsilon`).
  #[schemars(range(max = IQTREE_MODEL_EPSILON_MAX), extend("exclusiveMinimum" = 0.0))]
  pub model_epsilon: Option<f64>,
  /// Collapse the branches of near-zero length into polytomies (IQ-TREE `--polytomy`).
  pub polytomies: Option<bool>,
}

impl ParamArgs for IqtreeArgs {
  type Params = IqtreeParams;
  type Preset = IqtreePreset;

  fn preset(&self) -> Option<IqtreePreset> {
    self.preset
  }

  fn preset_args(preset: IqtreePreset) -> Self {
    match preset {
      IqtreePreset::Fast => Self {
        initial_trees: Some(2),
        stop: Some(IqtreeStop::Fixed { iterations: 2 }),
        model_epsilon: Some(0.05),
        ..Self::default()
      },
      IqtreePreset::Thorough => Self {
        initial_trees: Some(10),
        stop: Some(IqtreeStop::Fixed { iterations: 4 }),
        model_epsilon: Some(0.05),
        ..Self::default()
      },
      IqtreePreset::Full => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: IqtreeParams) -> IqtreeParams {
    let Self {
      preset: _,
      model,
      initial_trees,
      stop,
      model_epsilon,
      polytomies,
    } = *self;
    IqtreeParams {
      model: model.unwrap_or(params.model),
      initial_trees: initial_trees.unwrap_or(params.initial_trees),
      stop: stop.unwrap_or(params.stop),
      model_epsilon: model_epsilon.unwrap_or(params.model_epsilon),
      polytomies: polytomies.unwrap_or(params.polytomies),
    }
  }
}

/// Settings of the `iqtree` method: the maximum-likelihood tree search of IQ-TREE.
#[derive(Clone, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct IqtreeParams {
  /// Substitution model and rate variation across sites.
  pub model: IqtreeModel,
  /// Number of parsimony trees that start the search (IQ-TREE `-ninit`).
  #[default = 100]
  #[schemars(range(min = IQTREE_INITIAL_TREES_MIN, max = LIBRARY_COUNT_MAX))]
  pub initial_trees: usize,
  /// When the search stops.
  pub stop: IqtreeStop,
  /// Gain in log-likelihood below which IQ-TREE stops optimizing the model parameters (IQ-TREE `--epsilon`).
  #[default = 0.01]
  #[schemars(range(max = IQTREE_MODEL_EPSILON_MAX), extend("exclusiveMinimum" = 0.0))]
  pub model_epsilon: f64,
  /// Collapse the branches of near-zero length into polytomies (IQ-TREE `--polytomy`).
  pub polytomies: bool,
}

impl IqtreeParams {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    self.model.rates.validate("model.rates.categories")?;
    check_count("initial_trees", self.initial_trees, IQTREE_INITIAL_TREES_MIN)?;
    if let IqtreeStop::Fixed { iterations } = self.stop {
      check_count("stop.iterations", iterations, IQTREE_ITERATIONS_MIN)?;
    }
    check_above("model_epsilon", self.model_epsilon, 0.0)?;
    check_max("model_epsilon", self.model_epsilon, IQTREE_MODEL_EPSILON_MAX)
  }

  pub fn library_input(&self) -> LibraryInput {
    let Self {
      model,
      initial_trees,
      stop,
      model_epsilon,
      polytomies,
    } = *self;
    let iterations = match stop {
      IqtreeStop::NoImprovement => None,
      IqtreeStop::Fixed { iterations } => Some(iterations),
    };
    LibraryInput {
      model: model.model_string(),
      options: chain!(
        [o!("-ninit"), initial_trees.to_string()],
        iterations
          .into_iter()
          .flat_map(|iterations| [o!("-n"), iterations.to_string()]),
        [o!("--epsilon"), model_epsilon.to_string()],
        polytomies.then(|| o!("--polytomy")),
      )
      .collect_vec(),
      outgroup: None,
    }
  }
}

/// Named set of parameter values of the `iqtree` method. Each preset uses the GTR model.
#[derive(
  Clone,
  Copy,
  Debug,
  PartialEq,
  Eq,
  SmartDefault,
  strum_macros::Display,
  VariantNames,
  JsonSchema,
  Serialize,
  Deserialize,
)]
#[strum(serialize_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum IqtreePreset {
  /// The defaults of `augur tree`: 2 initial parsimony trees, 2 search iterations, model epsilon 0.05.
  #[default]
  Fast,
  /// The settings of the Nextstrain SARS-CoV-2 workflow: 10 initial parsimony trees, 4 search iterations, model
  /// epsilon 0.05.
  Thorough,
  /// The defaults of IQ-TREE: 100 initial parsimony trees, the search stops after 100 iterations without a better
  /// tree, model epsilon 0.01.
  Full,
}

/// Substitution model of IQ-TREE with the rate variation across sites.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct IqtreeModel {
  /// DNA substitution model.
  pub substitution: DnaSubstitution,
  /// Base frequencies counted in the alignment (`+F`). Without it, the substitution models with unequal base
  /// frequencies estimate them by maximum likelihood, and the others keep them equal.
  pub empirical_frequencies: bool,
  /// A share of invariable sites (`+I`).
  pub invariable_sites: bool,
  /// Rate variation across sites.
  pub rates: SiteRates,
}

impl IqtreeModel {
  pub fn model_string(&self) -> String {
    let rates = match self.rates {
      SiteRates::None => None,
      SiteRates::Gamma(RateCategories { categories }) => Some(format!("+G{categories}")),
      SiteRates::FreeRate(RateCategories { categories }) => Some(format!("+R{categories}")),
    };
    chain!(
      [o!(self.substitution.iqtree_name())],
      self.empirical_frequencies.then(|| o!("+F")),
      self.invariable_sites.then(|| o!("+I")),
      rates,
    )
    .join("")
  }
}

/// When the tree search of IQ-TREE stops.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum IqtreeStop {
  /// After 100 iterations in a row that find no better tree, the rule of IQ-TREE.
  #[default]
  NoImprovement,
  /// After a fixed number of iterations (IQ-TREE `-n`).
  Fixed {
    /// Number of search iterations.
    #[schemars(range(min = IQTREE_ITERATIONS_MIN, max = LIBRARY_COUNT_MAX))]
    iterations: usize,
  },
}
