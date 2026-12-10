use crate::build::params::{InvalidBuildParam, check_above, check_max, check_min};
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
pub const RATE_CATEGORIES_MIN: usize = 2;
pub const LIBRARY_COUNT_MAX: usize = 0x7FFF_FFFF;
pub const FASTTREE_CATEGORIES_MAX: usize = 1000;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LibraryInput {
  pub model: String,
  pub options: Vec<String>,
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
    }
  }
}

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
  pub substitution: IqtreeSubstitution,
  /// Base frequencies counted in the alignment (`+F`), instead of the base frequencies of the substitution model.
  pub empirical_frequencies: bool,
  /// A share of invariable sites (`+I`).
  pub invariable_sites: bool,
  /// Rate variation across sites.
  pub rates: IqtreeRates,
}

impl IqtreeModel {
  pub fn model_string(&self) -> String {
    let rates = match self.rates {
      IqtreeRates::None => None,
      IqtreeRates::Gamma(RateCategories { categories }) => Some(format!("+G{categories}")),
      IqtreeRates::FreeRate(RateCategories { categories }) => Some(format!("+R{categories}")),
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

/// DNA substitution model of IQ-TREE. The rates are those of the substitutions A-C, A-G, A-T, C-G, C-T, G-T; A-G
/// and C-T are transitions, the others transversions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum IqtreeSubstitution {
  /// `JC`: one rate, equal base frequencies.
  Jc,
  /// `F81`: one rate, unequal base frequencies.
  F81,
  /// `K2P`: one transition rate and one transversion rate, equal base frequencies.
  K2p,
  /// `HKY`: one transition rate and one transversion rate, unequal base frequencies.
  Hky,
  /// `TNe`: two transition rates and one transversion rate, equal base frequencies.
  Tne,
  /// `TN`: two transition rates and one transversion rate, unequal base frequencies.
  Tn,
  /// `K3P`: one transition rate, transversion rates A-C = G-T and A-T = C-G, equal base frequencies.
  K3p,
  /// `K3Pu`: one transition rate, transversion rates A-C = G-T and A-T = C-G, unequal base frequencies.
  K3pu,
  /// `TPM2`: one transition rate, transversion rates A-C = A-T and C-G = G-T, equal base frequencies.
  Tpm2,
  /// `TPM2u`: one transition rate, transversion rates A-C = A-T and C-G = G-T, unequal base frequencies.
  Tpm2u,
  /// `TPM3`: one transition rate, transversion rates A-C = C-G and A-T = G-T, equal base frequencies.
  Tpm3,
  /// `TPM3u`: one transition rate, transversion rates A-C = C-G and A-T = G-T, unequal base frequencies.
  Tpm3u,
  /// `TIMe`: two transition rates, transversion rates A-C = G-T and A-T = C-G, equal base frequencies.
  Time,
  /// `TIM`: two transition rates, transversion rates A-C = G-T and A-T = C-G, unequal base frequencies.
  Tim,
  /// `TIM2e`: two transition rates, transversion rates A-C = A-T and C-G = G-T, equal base frequencies.
  Tim2e,
  /// `TIM2`: two transition rates, transversion rates A-C = A-T and C-G = G-T, unequal base frequencies.
  Tim2,
  /// `TIM3e`: two transition rates, transversion rates A-C = C-G and A-T = G-T, equal base frequencies.
  Tim3e,
  /// `TIM3`: two transition rates, transversion rates A-C = C-G and A-T = G-T, unequal base frequencies.
  Tim3,
  /// `TVMe`: one transition rate and four transversion rates, equal base frequencies.
  Tvme,
  /// `TVM`: one transition rate and four transversion rates, unequal base frequencies.
  Tvm,
  /// `SYM`: six rates, equal base frequencies.
  Sym,
  /// `GTR`: six rates, unequal base frequencies.
  #[default]
  Gtr,
}

impl IqtreeSubstitution {
  pub const fn iqtree_name(self) -> &'static str {
    match self {
      Self::Jc => "JC",
      Self::F81 => "F81",
      Self::K2p => "K2P",
      Self::Hky => "HKY",
      Self::Tne => "TNe",
      Self::Tn => "TN",
      Self::K3p => "K3P",
      Self::K3pu => "K3Pu",
      Self::Tpm2 => "TPM2",
      Self::Tpm2u => "TPM2u",
      Self::Tpm3 => "TPM3",
      Self::Tpm3u => "TPM3u",
      Self::Time => "TIMe",
      Self::Tim => "TIM",
      Self::Tim2e => "TIM2e",
      Self::Tim2 => "TIM2",
      Self::Tim3e => "TIM3e",
      Self::Tim3 => "TIM3",
      Self::Tvme => "TVMe",
      Self::Tvm => "TVM",
      Self::Sym => "SYM",
      Self::Gtr => "GTR",
    }
  }
}

/// Rate variation across sites in IQ-TREE.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum IqtreeRates {
  /// One rate for all sites.
  #[default]
  None,
  /// Rates of a discrete gamma distribution (`+G`).
  Gamma(RateCategories),
  /// Rates and weights free of a distribution, the FreeRate model (`+R`).
  FreeRate(RateCategories),
}

impl IqtreeRates {
  fn validate(self, field: &'static str) -> Result<(), InvalidBuildParam> {
    match self {
      Self::None => Ok(()),
      Self::Gamma(RateCategories { categories }) | Self::FreeRate(RateCategories { categories }) => {
        check_count(field, categories, RATE_CATEGORIES_MIN)
      },
    }
  }
}

/// Number of rate categories.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct RateCategories {
  /// Number of rate categories.
  #[default = 4]
  #[schemars(range(min = RATE_CATEGORIES_MIN, max = LIBRARY_COUNT_MAX))]
  pub categories: usize,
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

/// Settings of the `fasttree` method: the approximately-maximum-likelihood tree search of FastTree, without support
/// values.
#[derive(Clone, Debug, PartialEq, Eq, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct FasttreeParams {
  /// Nucleotide substitution model.
  pub model: FasttreeModel,
  /// Rate variation across sites.
  pub rates: FasttreeRates,
}

impl FasttreeParams {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    match self.rates {
      FasttreeRates::None => Ok(()),
      FasttreeRates::Cat(FasttreeCat { categories, .. }) => {
        check_min("rates.categories", categories, RATE_CATEGORIES_MIN)?;
        check_max("rates.categories", categories, FASTTREE_CATEGORIES_MAX)
      },
    }
  }

  pub fn library_input(&self) -> LibraryInput {
    let model = match self.model {
      FasttreeModel::Jc => None,
      FasttreeModel::Gtr => Some(o!("-gtr")),
    };
    let rates = match self.rates {
      FasttreeRates::None => vec![o!("-nocat")],
      FasttreeRates::Cat(FasttreeCat { categories, gamma }) => {
        chain!([o!("-cat"), categories.to_string()], gamma.then(|| o!("-gamma"))).collect_vec()
      },
    };
    LibraryInput {
      model: String::new(),
      options: chain!([o!("-nt"), o!("-nosupport")], model, rates).collect_vec(),
    }
  }
}

/// Parameters of the `fasttree` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct FasttreeArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<FasttreePreset>,
  /// Nucleotide substitution model.
  pub model: Option<FasttreeModel>,
  /// Rate variation across sites.
  pub rates: Option<FasttreeRates>,
}

impl ParamArgs for FasttreeArgs {
  type Params = FasttreeParams;
  type Preset = FasttreePreset;

  fn preset(&self) -> Option<FasttreePreset> {
    self.preset
  }

  fn preset_args(preset: FasttreePreset) -> Self {
    match preset {
      FasttreePreset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: FasttreeParams) -> FasttreeParams {
    let Self {
      preset: _,
      model,
      rates,
    } = *self;
    FasttreeParams {
      model: model.unwrap_or(params.model),
      rates: rates.unwrap_or(params.rates),
    }
  }
}

/// Named set of parameter values of the `fasttree` method.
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
pub enum FasttreePreset {
  /// The nucleotide defaults of FastTree: the Jukes-Cantor model with 20 CAT rate categories.
  #[default]
  Default,
}

/// Nucleotide substitution model of FastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum FasttreeModel {
  /// Jukes-Cantor: one rate, equal base frequencies.
  #[default]
  Jc,
  /// Generalized time-reversible: six rates, unequal base frequencies (FastTree `-gtr`).
  Gtr,
}

/// Rate variation across sites in FastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum FasttreeRates {
  /// One rate for all sites (FastTree `-nocat`).
  None,
  /// CAT approximation: each site takes the rate of one of a fixed number of categories (FastTree `-cat`).
  #[default]
  Cat(FasttreeCat),
}

/// CAT approximation of the rate variation across sites in FastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct FasttreeCat {
  /// Number of rate categories.
  #[default = 20]
  #[schemars(range(min = RATE_CATEGORIES_MIN, max = FASTTREE_CATEGORIES_MAX))]
  pub categories: usize,
  /// After the search, rescale the branch lengths to a discrete gamma distribution of rates with the same number of
  /// categories (FastTree `-gamma`).
  pub gamma: bool,
}

/// Settings of the `cmaple` method: the maximum-likelihood tree search of CMAPLE.
#[derive(Clone, Debug, PartialEq, Eq, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct CmapleParams {
  /// DNA substitution model.
  pub model: CmapleModel,
}

impl CmapleParams {
  pub fn library_input(&self) -> LibraryInput {
    LibraryInput {
      model: o!(self.model.cmaple_name()),
      options: vec![],
    }
  }
}

/// Parameters of the `cmaple` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct CmapleArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<CmaplePreset>,
  /// DNA substitution model.
  pub model: Option<CmapleModel>,
}

impl ParamArgs for CmapleArgs {
  type Params = CmapleParams;
  type Preset = CmaplePreset;

  fn preset(&self) -> Option<CmaplePreset> {
    self.preset
  }

  fn preset_args(preset: CmaplePreset) -> Self {
    match preset {
      CmaplePreset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: CmapleParams) -> CmapleParams {
    let Self { preset: _, model } = *self;
    CmapleParams {
      model: model.unwrap_or(params.model),
    }
  }
}

/// Named set of parameter values of the `cmaple` method.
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
pub enum CmaplePreset {
  /// The GTR model.
  #[default]
  Default,
}

/// DNA substitution model of CMAPLE.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum CmapleModel {
  /// Jukes-Cantor: one rate, equal base frequencies.
  Jc,
  /// Generalized time-reversible: six rates, unequal base frequencies.
  #[default]
  Gtr,
  /// Unrestricted: twelve rates, a model that is not time-reversible.
  Unrest,
}

impl CmapleModel {
  pub const fn cmaple_name(self) -> &'static str {
    match self {
      Self::Jc => "JC",
      Self::Gtr => "GTR",
      Self::Unrest => "UNREST",
    }
  }
}

fn check_count(field: &'static str, value: usize, min: usize) -> Result<(), InvalidBuildParam> {
  check_min(field, value, min)?;
  check_max(field, value, LIBRARY_COUNT_MAX)
}
