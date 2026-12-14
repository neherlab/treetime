use crate::build::library_params::input::{
  LIBRARY_COUNT_MAX, LibraryInput, check_count, check_finite, check_range, check_unique_names, outgroup,
};
use crate::build::params::{InvalidBuildParam, check_min};
use crate::build::resolve::ParamArgs;
use crate::o;
use deser::{Deserialize, Serialize};
use itertools::{Itertools, chain};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use strum_macros::VariantNames;
use treetime_schema::skip_serializing_optionals;

pub const RAXML8_CATEGORIES_MIN: usize = 1;
pub const RAXML8_CATEGORIES_MAX: usize = 1000;
pub const RAXML8_START_TREES_MIN: usize = 1;
pub const RAXML8_START_TREES_MAX: usize = 1000;
pub const RAXML8_MODEL_EPSILON_MIN: f64 = 1e-6;

/// Settings of the `raxml8` method: the maximum-likelihood tree search of RAxML 8, with the defaults of `augur tree`
/// and TreeTime 0.x.
#[derive(Clone, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct Raxml8Params {
  /// Search algorithm (`-f`, `-y`, `-X`).
  pub search: Raxml8Search,
  /// Substitution model (`--JC69`, `--K80`, `--HKY85`; the GTR default needs no flag).
  pub model: Raxml8Model,
  /// Base frequencies (`X` suffix of the model).
  pub frequencies: Raxml8Frequencies,
  /// Optimizer of the substitution rates (`--no-bfgs`).
  pub rate_optimizer: Raxml8RateOptimizer,
  /// Rate variation across sites (`-m` with `-c`).
  pub rates: Raxml8Rates,
  /// Run the final optimization of the search (`-F` when off). In `rapid-hill-climbing`,
  /// `rapid-hill-climbing-no-cutoff`, and `random-order`, CAT searches end with a GAMMA optimization stage unless
  /// this is off; when off, the result is the best run's tree without branch lengths and without `outgroup`
  /// orientation. `thorough-spr` and `experimental-e`/`experimental-f` have no CAT-to-GAMMA stage.
  #[default = true]
  pub final_optimization: bool,
  /// Rate heterogeneity of the CAT model (`-V` when off). Only the CAT rates accept it off.
  #[default = true]
  pub rate_heterogeneity: bool,
  /// Use the median of each category of the discrete GAMMA rates in place of the mean (`-u`).
  pub gamma_median: bool,
  /// A share of invariable sites (`I` suffix of the model). RAxML 8 lowers the model epsilon to 0.001 with it.
  pub invariable_sites: bool,
  /// Ascertainment bias correction, for alignments that contain only variable sites (`ASC_` prefix of the model with
  /// `--asc-corr`).
  pub ascertainment_bias: Raxml8AscertainmentBias,
  /// Gain in log-likelihood below which RAxML 8 stops optimizing the model parameters (`-e`).
  #[default = 0.1]
  #[schemars(range(min = RAXML8_MODEL_EPSILON_MIN))]
  pub model_epsilon: f64,
  /// Start trees of the searches (`-d`, `-N`).
  pub start_trees: Raxml8StartTrees,
  /// Initial radius of the SPR moves (`-i`).
  pub spr_radius: Raxml8SprRadius,
  /// Stop the search when the Robinson-Foulds distance of two SPR cycles is below 1 percent (`-D`).
  pub convergence_stop: bool,
  /// Compress identical alignment columns into patterns (`-H` when off).
  #[default = true]
  pub pattern_compression: bool,
  /// Save memory for gappy alignments (`-U`). The generic WebAssembly kernels lack it, and it does not combine with
  /// the GAMMA model with invariable sites.
  pub save_memory: bool,
  /// Sequences that consist entirely of undetermined values (`-O`). RAxML 8 rejects them by default; the default
  /// here is `keep`.
  pub undetermined_sequences: Raxml8Undetermined,
  /// Samples that RAxML 8 draws the tree from (`-o`). Ignored by `experimental-e`, `experimental-f`, and when
  /// `final_optimization` is off in `rapid-hill-climbing`, `rapid-hill-climbing-no-cutoff`, or `random-order`. Empty:
  /// none.
  pub outgroup: Vec<String>,
}

impl Raxml8Params {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    self.rates.validate()?;
    check_finite("model_epsilon", self.model_epsilon)?;
    check_min("model_epsilon", self.model_epsilon, RAXML8_MODEL_EPSILON_MIN)?;
    self.start_trees.validate()?;
    self.spr_radius.validate()?;
    check_unique_names("outgroup", &self.outgroup)
  }

  pub fn library_input(&self) -> LibraryInput {
    let &Self {
      search,
      model,
      frequencies,
      rate_optimizer,
      rates,
      final_optimization,
      rate_heterogeneity,
      gamma_median,
      invariable_sites,
      ascertainment_bias,
      model_epsilon,
      start_trees,
      spr_radius,
      convergence_stop,
      pattern_compression,
      save_memory,
      undetermined_sequences,
      ..
    } = self;
    let model_name = chain!(
      ascertainment_bias.prefix(),
      ["GTR"],
      [rates.name()],
      invariable_sites.then_some("I"),
      frequencies.suffix(),
    )
    .join("");
    LibraryInput {
      model: model_name,
      options: chain!(
        search.options(),
        model.options(),
        rate_optimizer.options(),
        rates.options(),
        flag(!final_optimization, "-F"),
        flag(!rate_heterogeneity, "-V"),
        flag(gamma_median, "-u"),
        [o!("-e"), model_epsilon.to_string()],
        start_trees.options(),
        spr_radius.options(),
        flag(convergence_stop, "-D"),
        flag(!pattern_compression, "-H"),
        flag(save_memory, "-U"),
        flag(undetermined_sequences == Raxml8Undetermined::Keep, "-O"),
        ascertainment_bias.options(),
      )
      .collect_vec(),
      outgroup: outgroup("-o", &self.outgroup),
    }
  }
}

/// Parameters of the `raxml8` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct Raxml8Args {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<Raxml8Preset>,
  /// Search algorithm (`-f`, `-y`, `-X`).
  pub search: Option<Raxml8Search>,
  /// Substitution model (`--JC69`, `--K80`, `--HKY85`; the GTR default needs no flag).
  pub model: Option<Raxml8Model>,
  /// Base frequencies (`X` suffix of the model).
  pub frequencies: Option<Raxml8Frequencies>,
  /// Optimizer of the substitution rates (`--no-bfgs`).
  pub rate_optimizer: Option<Raxml8RateOptimizer>,
  /// Rate variation across sites (`-m` with `-c`).
  pub rates: Option<Raxml8Rates>,
  /// Run the final optimization of the search (`-F` when off). In `rapid-hill-climbing`,
  /// `rapid-hill-climbing-no-cutoff`, and `random-order`, CAT searches end with a GAMMA optimization stage unless
  /// this is off; when off, the result is the best run's tree without branch lengths and without `outgroup`
  /// orientation. `thorough-spr` and `experimental-e`/`experimental-f` have no CAT-to-GAMMA stage.
  pub final_optimization: Option<bool>,
  /// Rate heterogeneity of the CAT model (`-V` when off). Only the CAT rates accept it off.
  pub rate_heterogeneity: Option<bool>,
  /// Use the median of each category of the discrete GAMMA rates in place of the mean (`-u`).
  pub gamma_median: Option<bool>,
  /// A share of invariable sites (`I` suffix of the model). RAxML 8 lowers the model epsilon to 0.001 with it.
  pub invariable_sites: Option<bool>,
  /// Ascertainment bias correction, for alignments that contain only variable sites (`ASC_` prefix of the model with
  /// `--asc-corr`).
  pub ascertainment_bias: Option<Raxml8AscertainmentBias>,
  /// Gain in log-likelihood below which RAxML 8 stops optimizing the model parameters (`-e`).
  #[schemars(range(min = RAXML8_MODEL_EPSILON_MIN))]
  pub model_epsilon: Option<f64>,
  /// Start trees of the searches (`-d`, `-N`).
  pub start_trees: Option<Raxml8StartTrees>,
  /// Initial radius of the SPR moves (`-i`).
  pub spr_radius: Option<Raxml8SprRadius>,
  /// Stop the search when the Robinson-Foulds distance of two SPR cycles is below 1 percent (`-D`).
  pub convergence_stop: Option<bool>,
  /// Compress identical alignment columns into patterns (`-H` when off).
  pub pattern_compression: Option<bool>,
  /// Save memory for gappy alignments (`-U`). The generic WebAssembly kernels lack it, and it does not combine with
  /// the GAMMA model with invariable sites.
  pub save_memory: Option<bool>,
  /// Sequences that consist entirely of undetermined values (`-O`). RAxML 8 rejects them by default; the default
  /// here is `keep`.
  pub undetermined_sequences: Option<Raxml8Undetermined>,
  /// Samples that RAxML 8 draws the tree from (`-o`). Ignored by `experimental-e`, `experimental-f`, and when
  /// `final_optimization` is off in `rapid-hill-climbing`, `rapid-hill-climbing-no-cutoff`, or `random-order`. Empty:
  /// none.
  pub outgroup: Option<Vec<String>>,
}

impl ParamArgs for Raxml8Args {
  type Params = Raxml8Params;
  type Preset = Raxml8Preset;

  fn preset(&self) -> Option<Raxml8Preset> {
    self.preset
  }

  fn preset_args(preset: Raxml8Preset) -> Self {
    match preset {
      Raxml8Preset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: Raxml8Params) -> Raxml8Params {
    let Self {
      preset: _,
      search,
      model,
      frequencies,
      rate_optimizer,
      rates,
      final_optimization,
      rate_heterogeneity,
      gamma_median,
      invariable_sites,
      ascertainment_bias,
      model_epsilon,
      start_trees,
      spr_radius,
      convergence_stop,
      pattern_compression,
      save_memory,
      undetermined_sequences,
      outgroup,
    } = self.clone();
    Raxml8Params {
      search: search.unwrap_or(params.search),
      model: model.unwrap_or(params.model),
      frequencies: frequencies.unwrap_or(params.frequencies),
      rate_optimizer: rate_optimizer.unwrap_or(params.rate_optimizer),
      rates: rates.unwrap_or(params.rates),
      final_optimization: final_optimization.unwrap_or(params.final_optimization),
      rate_heterogeneity: rate_heterogeneity.unwrap_or(params.rate_heterogeneity),
      gamma_median: gamma_median.unwrap_or(params.gamma_median),
      invariable_sites: invariable_sites.unwrap_or(params.invariable_sites),
      ascertainment_bias: ascertainment_bias.unwrap_or(params.ascertainment_bias),
      model_epsilon: model_epsilon.unwrap_or(params.model_epsilon),
      start_trees: start_trees.unwrap_or(params.start_trees),
      spr_radius: spr_radius.unwrap_or(params.spr_radius),
      convergence_stop: convergence_stop.unwrap_or(params.convergence_stop),
      pattern_compression: pattern_compression.unwrap_or(params.pattern_compression),
      save_memory: save_memory.unwrap_or(params.save_memory),
      undetermined_sequences: undetermined_sequences.unwrap_or(params.undetermined_sequences),
      outgroup: outgroup.unwrap_or(params.outgroup),
    }
  }
}

/// Named set of parameter values of the `raxml8` method.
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
pub enum Raxml8Preset {
  /// The settings of `augur tree` and TreeTime 0.x: rapid hill climbing (`-f d`) under the `GTRCAT` model with 25
  /// rate categories (`-c 25`).
  #[default]
  Default,
}

/// Search algorithm of RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Raxml8Search {
  /// Rapid hill climbing from a parsimony tree (`-f d`).
  #[default]
  RapidHillClimbing,
  /// Rapid hill climbing without its cutoff (`-f o`).
  RapidHillClimbingNoCutoff,
  /// Rapid hill climbing with the subtrees in random order (`-f t`).
  RandomOrder,
  /// Thorough SPR optimization of one start tree (`-f T`). Optimizes directly in the selected rate model with no
  /// CAT-to-GAMMA stage.
  ThoroughSpr,
  /// Fast search (`-f E`). Experimental; no CAT-to-GAMMA stage, no branch lengths, and ignores `outgroup`.
  ExperimentalE,
  /// Fast search with more SPR moves (`-f F`). Experimental; no CAT-to-GAMMA stage, no branch lengths, and ignores
  /// `outgroup`.
  ExperimentalF,
  /// Only the randomized stepwise-addition parsimony tree with its parsimony SPR moves (`-y`). The tree has no
  /// branch lengths.
  Parsimony,
  /// Only the randomized stepwise-addition parsimony tree, without SPR moves (`-X`). The tree has no branch
  /// lengths.
  ParsimonyStepwiseAddition,
}

impl Raxml8Search {
  fn options(self) -> Vec<String> {
    match self {
      Self::RapidHillClimbing => vec![o!("-f"), o!("d")],
      Self::RapidHillClimbingNoCutoff => vec![o!("-f"), o!("o")],
      Self::RandomOrder => vec![o!("-f"), o!("t")],
      Self::ThoroughSpr => vec![o!("-f"), o!("T")],
      Self::ExperimentalE => vec![o!("-f"), o!("E")],
      Self::ExperimentalF => vec![o!("-f"), o!("F")],
      Self::Parsimony => vec![o!("-y")],
      Self::ParsimonyStepwiseAddition => vec![o!("-X")],
    }
  }
}

/// Substitution model of RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Raxml8Model {
  /// Jukes-Cantor: one rate, equal base frequencies (`--JC69`).
  Jc,
  /// Kimura two-parameter: one transition rate and one transversion rate, equal base frequencies (`--K80`).
  K80,
  /// Hasegawa-Kishino-Yano: one transition rate and one transversion rate, unequal base frequencies (`--HKY85`).
  Hky,
  /// Generalized time-reversible: six rates, unequal base frequencies.
  #[default]
  Gtr,
}

impl Raxml8Model {
  fn options(self) -> Vec<String> {
    match self {
      Self::Jc => vec![o!("--JC69")],
      Self::K80 => vec![o!("--K80")],
      Self::Hky => vec![o!("--HKY85")],
      Self::Gtr => vec![],
    }
  }
}

/// Base frequencies of the substitution model of RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Raxml8Frequencies {
  /// Base frequencies counted in the alignment.
  #[default]
  Empirical,
  /// Base frequencies estimated by maximum likelihood (`X` suffix of the model).
  Estimated,
}

impl Raxml8Frequencies {
  const fn suffix(self) -> Option<&'static str> {
    match self {
      Self::Empirical => None,
      Self::Estimated => Some("X"),
    }
  }
}

/// Optimizer of the substitution rates of RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Raxml8RateOptimizer {
  /// BFGS.
  #[default]
  Bfgs,
  /// Brent (`--no-bfgs`).
  Brent,
}

impl Raxml8RateOptimizer {
  fn options(self) -> Vec<String> {
    match self {
      Self::Bfgs => vec![],
      Self::Brent => vec![o!("--no-bfgs")],
    }
  }
}

/// Rate variation across sites in RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum Raxml8Rates {
  /// CAT approximation: each site takes the rate of one of a fixed number of categories (`CAT`, `-c`).
  #[default]
  Cat(Raxml8Cat),
  /// Discrete gamma distribution of rates with 4 categories (`GAMMA`).
  Gamma,
}

impl Raxml8Rates {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Cat(Raxml8Cat { categories }) => check_range(
        "rates.categories",
        categories,
        RAXML8_CATEGORIES_MIN,
        RAXML8_CATEGORIES_MAX,
      ),
      Self::Gamma => Ok(()),
    }
  }

  const fn name(self) -> &'static str {
    match self {
      Self::Cat(_) => "CAT",
      Self::Gamma => "GAMMA",
    }
  }

  fn options(self) -> Vec<String> {
    match self {
      Self::Cat(Raxml8Cat { categories }) => vec![o!("-c"), categories.to_string()],
      Self::Gamma => vec![],
    }
  }
}

/// CAT approximation of the rate variation across sites in RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct Raxml8Cat {
  /// Number of rate categories.
  #[default = 25]
  #[schemars(range(min = RAXML8_CATEGORIES_MIN, max = RAXML8_CATEGORIES_MAX))]
  pub categories: usize,
}

/// Ascertainment bias correction in RAxML 8, for alignments that contain only variable sites.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Raxml8AscertainmentBias {
  /// No correction.
  #[default]
  None,
  /// The correction of Lewis (`ASC_` prefix of the model, `--asc-corr lewis`).
  Lewis,
}

impl Raxml8AscertainmentBias {
  const fn prefix(self) -> Option<&'static str> {
    match self {
      Self::None => None,
      Self::Lewis => Some("ASC_"),
    }
  }

  fn options(self) -> Vec<String> {
    match self {
      Self::None => vec![],
      Self::Lewis => vec![o!("--asc-corr"), o!("lewis")],
    }
  }
}

/// Start trees of the searches of RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct Raxml8StartTrees {
  /// Kind of the start trees.
  pub kind: Raxml8StartTreeKind,
  /// Number of searches from different start trees. The best tree is the result (`-N`).
  #[default = 1]
  #[schemars(range(min = RAXML8_START_TREES_MIN, max = RAXML8_START_TREES_MAX))]
  pub count: usize,
}

impl Raxml8StartTrees {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    check_range(
      "start_trees.count",
      self.count,
      RAXML8_START_TREES_MIN,
      RAXML8_START_TREES_MAX,
    )
  }

  fn options(self) -> Vec<String> {
    chain!(
      flag(self.kind == Raxml8StartTreeKind::Random, "-d"),
      [o!("-N"), self.count.to_string()],
    )
    .collect_vec()
  }
}

/// Kind of the start trees of RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Raxml8StartTreeKind {
  /// Randomized stepwise-addition parsimony trees.
  #[default]
  Parsimony,
  /// Random trees (`-d`).
  Random,
}

/// Initial radius of the SPR moves of RAxML 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum Raxml8SprRadius {
  /// The radius that RAxML 8 determines.
  #[default]
  Auto,
  /// A fixed radius (`-i`).
  Fixed {
    /// Initial radius of the SPR moves.
    #[schemars(range(min = 1, max = LIBRARY_COUNT_MAX))]
    radius: usize,
  },
}

impl Raxml8SprRadius {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Auto => Ok(()),
      Self::Fixed { radius } => check_count("spr_radius.radius", radius, 1),
    }
  }

  fn options(self) -> Vec<String> {
    match self {
      Self::Auto => vec![],
      Self::Fixed { radius } => vec![o!("-i"), radius.to_string()],
    }
  }
}

/// Sequences of RAxML 8 that consist entirely of undetermined values.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Raxml8Undetermined {
  /// Keep them in the tree (`-O`).
  #[default]
  Keep,
  /// Fail the build.
  Error,
}

fn flag(enabled: bool, name: &'static str) -> Option<String> {
  enabled.then(|| o!(name))
}
