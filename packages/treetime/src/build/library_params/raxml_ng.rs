use crate::build::library_params::input::{
  LIBRARY_COUNT_MAX, LibraryInput, check_count, check_finite, check_range, check_unique_names, flag, format_real,
  outgroup,
};
use crate::build::library_params::raxml_ng_model::RaxmlNgModel;
use crate::build::params::{InvalidBuildParam, check_above, check_min};
use crate::build::resolve::ParamArgs;
use crate::o;
use deser::{Deserialize, Serialize};
use itertools::{Itertools, chain};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use strum_macros::VariantNames;
use treetime_schema::skip_serializing_optionals;

pub const RAXMLNG_DIFFICULTY_TREES_MIN: usize = 2;
pub const RAXMLNG_DIFFICULTY_TREES_MAX: usize = 0xFFFF;
pub const RAXMLNG_START_TREES_MAX: usize = 0x3FFF_FFFF;
pub const RAXMLNG_BRANCH_LENGTH_MIN: f64 = 1e-300;

/// Parameters of the `raxml-ng` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct RaxmlNgArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<RaxmlNgPreset>,
  /// Run the fast tree search of RAxML-NG (`--fast`): one parsimony start tree, the simplified topology search, the
  /// KH-mult stop rule, parsimony SPR moves, EM-Brent FreeRate optimization, and no difficulty prediction. The other
  /// fields override its settings.
  pub fast: Option<bool>,
  /// Substitution model, base frequencies, invariable sites, rate variation, and ascertainment bias correction
  /// (`--model`).
  pub model: Option<RaxmlNgModel>,
  /// Topology search (`--opt-topology`). Default: `adaptive`.
  pub topology: Option<RaxmlNgTopology>,
  /// Stop rule of the search (`--stop-rule`). Default: the rule of the topology search. Only the `simplified` search,
  /// and the `adaptive` and `adaptive-fast` searches with a difficulty prediction, read it; `classic`, `rbs`, `nni`,
  /// and `none` ignore it.
  pub stop_rule: Option<RaxmlNgStopRule>,
  /// Start trees (`--tree`). Default when omitted: the count that the difficulty prediction gives, or 10 random and
  /// 10 parsimony trees without prediction; when `fast` is on and `start_trees` is omitted, RAxML-NG starts from 1
  /// parsimony tree (`pars{1}`). Passing `auto` explicitly with `fast` overrides `pars{1}` with `--tree auto` and
  /// falls back to 10 random and 10 parsimony trees unless `topology` is `adaptive-fast`.
  pub start_trees: Option<RaxmlNgStartTrees>,
  /// Parsimony trees of the difficulty prediction that sets the number of start trees (`--pythia-trees`). Default:
  /// 24.
  #[schemars(range(min = RAXMLNG_DIFFICULTY_TREES_MIN, max = RAXMLNG_DIFFICULTY_TREES_MAX))]
  pub difficulty_trees: Option<usize>,
  /// Parsimony SPR moves on the parsimony start trees (`--extra pars-spr`, `--extra pars-nospr`). Default: off.
  pub parsimony_spr: Option<bool>,
  /// Start branch lengths of the parsimony start trees (`--extra brlen-start-pars`, `--extra brlen-start-fixed`).
  /// Default: `parsimony`.
  pub parsimony_branch_lengths: Option<RaxmlNgStartBranchLengths>,
  /// Gain in log-likelihood below which the search stops improving the tree (`--lh-epsilon`). Also turns the stop
  /// rule off unless `stop_rule` is given. Default: 10.
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub lh_epsilon: Option<f64>,
  /// Gain in log-likelihood below which the optimization of branch length triplets stops (`--lh-epsilon-triplet`).
  /// Default: 1000.
  #[schemars(range(min = 0.0))]
  pub lh_epsilon_triplet: Option<f64>,
  /// Radius of the SPR moves (`--spr-radius`). Default: `auto`, which RAxML-NG detects.
  pub spr_radius: Option<RaxmlNgSprRadius>,
  /// Multiplier of the mean log-likelihood decrease for stopping SPR descent into subtrees (`--spr-cutoff`).
  /// Default: 1.0.
  pub spr_cutoff: Option<RaxmlNgSprCutoff>,
  /// Minimum branch length (`--blmin`). Also sets the decimals of the branch lengths of the tree. Default: 1e-6.
  #[schemars(range(min = RAXMLNG_BRANCH_LENGTH_MIN))]
  pub branch_length_min: Option<f64>,
  /// Maximum branch length (`--blmax`). RAxML-NG rejects a value that is not above the minimum branch length. Default:
  /// 100.
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub branch_length_max: Option<f64>,
  /// Branch length optimization (`--blopt`). Default: `nr-fast`.
  pub branch_length_method: Option<RaxmlNgBranchLengthMethod>,
  /// Optimize the model parameters (`--opt-model`). Default: on.
  pub optimize_model: Option<bool>,
  /// Optimize the branch lengths (`--opt-branches`). Default: on.
  pub optimize_branches: Option<bool>,
  /// Optimization of the FreeRate model (`--opt-freerate`). Default: `auto`.
  pub freerate_method: Option<RaxmlNgFreerateMethod>,
  /// Compress identical alignment columns into patterns (`--pat-comp`). The adaptive search and the difficulty
  /// prediction need it. Default: on.
  pub pattern_compression: Option<bool>,
  /// Likelihood kernel (`--site-repeats`, `--tip-inner`). Default: `site-repeats`.
  pub likelihood_kernel: Option<RaxmlNgKernel>,
  /// Per-rate scalers of the conditional likelihood vectors (`--rate-scalers`). Default: `auto`. RAxML-NG turns the
  /// scalers on above 2,000 sequences whatever the value, so `off` has no effect there, and they apply only to models
  /// with more than one rate category.
  pub rate_scalers: Option<RaxmlNgRateScalers>,
  /// Sequences that consist entirely of undetermined values (`--extra seq-allgap-*`). RAxML-NG fails on them by
  /// default; the default here is `keep`. With `remove`, the tree lacks the removed sequences.
  pub undetermined_sequences: Option<RaxmlNgUndetermined>,
  /// Duplicate sequences (`--extra seq-dup-*`). With `remove`, the tree lacks the removed sequences.
  pub duplicate_sequences: Option<RaxmlNgDuplicates>,
  /// Samples that RAxML-NG draws the tree from. The search ignores the outgroup (`--outgroup`). Empty: none.
  pub outgroup: Option<Vec<String>>,
}

impl ParamArgs for RaxmlNgArgs {
  type Params = RaxmlNgParams;
  type Preset = RaxmlNgPreset;

  fn preset(&self) -> Option<RaxmlNgPreset> {
    self.preset
  }

  fn preset_args(preset: RaxmlNgPreset) -> Self {
    match preset {
      RaxmlNgPreset::Default => Self::default(),
      RaxmlNgPreset::Fast => Self {
        fast: Some(true),
        ..Self::default()
      },
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: RaxmlNgParams) -> RaxmlNgParams {
    let Self {
      preset: _,
      fast,
      model,
      topology,
      stop_rule,
      start_trees,
      difficulty_trees,
      parsimony_spr,
      parsimony_branch_lengths,
      lh_epsilon,
      lh_epsilon_triplet,
      spr_radius,
      spr_cutoff,
      branch_length_min,
      branch_length_max,
      branch_length_method,
      optimize_model,
      optimize_branches,
      freerate_method,
      pattern_compression,
      likelihood_kernel,
      rate_scalers,
      undetermined_sequences,
      duplicate_sequences,
      outgroup,
    } = self.clone();
    RaxmlNgParams {
      fast: fast.unwrap_or(params.fast),
      model: model.unwrap_or(params.model),
      topology: topology.or(params.topology),
      stop_rule: stop_rule.or(params.stop_rule),
      start_trees: start_trees.or(params.start_trees),
      difficulty_trees: difficulty_trees.or(params.difficulty_trees),
      parsimony_spr: parsimony_spr.or(params.parsimony_spr),
      parsimony_branch_lengths: parsimony_branch_lengths.or(params.parsimony_branch_lengths),
      lh_epsilon: lh_epsilon.or(params.lh_epsilon),
      lh_epsilon_triplet: lh_epsilon_triplet.or(params.lh_epsilon_triplet),
      spr_radius: spr_radius.unwrap_or(params.spr_radius),
      spr_cutoff: spr_cutoff.or(params.spr_cutoff),
      branch_length_min: branch_length_min.or(params.branch_length_min),
      branch_length_max: branch_length_max.or(params.branch_length_max),
      branch_length_method: branch_length_method.or(params.branch_length_method),
      optimize_model: optimize_model.or(params.optimize_model),
      optimize_branches: optimize_branches.or(params.optimize_branches),
      freerate_method: freerate_method.or(params.freerate_method),
      pattern_compression: pattern_compression.or(params.pattern_compression),
      likelihood_kernel: likelihood_kernel.or(params.likelihood_kernel),
      rate_scalers: rate_scalers.unwrap_or(params.rate_scalers),
      undetermined_sequences: undetermined_sequences.unwrap_or(params.undetermined_sequences),
      duplicate_sequences: duplicate_sequences.unwrap_or(params.duplicate_sequences),
      outgroup: outgroup.unwrap_or(params.outgroup),
    }
  }
}

/// Settings of the `raxml-ng` method: the maximum-likelihood tree search of RAxML-NG. Each field left out takes the
/// default of RAxML-NG, which the field names.
#[derive(Clone, Debug, PartialEq, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(deny_unknown_fields, skip_serializing_optionals)]
pub struct RaxmlNgParams {
  /// Run the fast tree search of RAxML-NG (`--fast`): one parsimony start tree, the simplified topology search, the
  /// KH-mult stop rule, parsimony SPR moves, EM-Brent FreeRate optimization, and no difficulty prediction. The other
  /// fields override its settings.
  pub fast: bool,
  /// Substitution model, base frequencies, invariable sites, rate variation, and ascertainment bias correction
  /// (`--model`).
  pub model: RaxmlNgModel,
  /// Topology search (`--opt-topology`). Default: `adaptive`.
  pub topology: Option<RaxmlNgTopology>,
  /// Stop rule of the search (`--stop-rule`). Default: the rule of the topology search. Only the `simplified` search,
  /// and the `adaptive` and `adaptive-fast` searches with a difficulty prediction, read it; `classic`, `rbs`, `nni`,
  /// and `none` ignore it.
  pub stop_rule: Option<RaxmlNgStopRule>,
  /// Start trees (`--tree`). Default when omitted: the count that the difficulty prediction gives, or 10 random and
  /// 10 parsimony trees without prediction; when `fast` is on and `start_trees` is omitted, RAxML-NG starts from 1
  /// parsimony tree (`pars{1}`). Passing `auto` explicitly with `fast` overrides `pars{1}` with `--tree auto` and
  /// falls back to 10 random and 10 parsimony trees unless `topology` is `adaptive-fast`.
  pub start_trees: Option<RaxmlNgStartTrees>,
  /// Parsimony trees of the difficulty prediction that sets the number of start trees (`--pythia-trees`). Default:
  /// 24.
  #[schemars(range(min = RAXMLNG_DIFFICULTY_TREES_MIN, max = RAXMLNG_DIFFICULTY_TREES_MAX))]
  pub difficulty_trees: Option<usize>,
  /// Parsimony SPR moves on the parsimony start trees (`--extra pars-spr`, `--extra pars-nospr`). Default: off.
  pub parsimony_spr: Option<bool>,
  /// Start branch lengths of the parsimony start trees (`--extra brlen-start-pars`, `--extra brlen-start-fixed`).
  /// Default: `parsimony`.
  pub parsimony_branch_lengths: Option<RaxmlNgStartBranchLengths>,
  /// Gain in log-likelihood below which the search stops improving the tree (`--lh-epsilon`). Also turns the stop
  /// rule off unless `stop_rule` is given. Default: 10.
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub lh_epsilon: Option<f64>,
  /// Gain in log-likelihood below which the optimization of branch length triplets stops (`--lh-epsilon-triplet`).
  /// Default: 1000.
  #[schemars(range(min = 0.0))]
  pub lh_epsilon_triplet: Option<f64>,
  /// Radius of the SPR moves (`--spr-radius`). Default: `auto`, which RAxML-NG detects.
  pub spr_radius: RaxmlNgSprRadius,
  /// Multiplier of the mean log-likelihood decrease for stopping SPR descent into subtrees (`--spr-cutoff`).
  /// Default: 1.0.
  pub spr_cutoff: Option<RaxmlNgSprCutoff>,
  /// Minimum branch length (`--blmin`). Also sets the decimals of the branch lengths of the tree. Default: 1e-6.
  #[schemars(range(min = RAXMLNG_BRANCH_LENGTH_MIN))]
  pub branch_length_min: Option<f64>,
  /// Maximum branch length (`--blmax`). RAxML-NG rejects a value that is not above the minimum branch length. Default:
  /// 100.
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub branch_length_max: Option<f64>,
  /// Branch length optimization (`--blopt`). Default: `nr-fast`.
  pub branch_length_method: Option<RaxmlNgBranchLengthMethod>,
  /// Optimize the model parameters (`--opt-model`). Default: on.
  pub optimize_model: Option<bool>,
  /// Optimize the branch lengths (`--opt-branches`). Default: on.
  pub optimize_branches: Option<bool>,
  /// Optimization of the FreeRate model (`--opt-freerate`). Default: `auto`.
  pub freerate_method: Option<RaxmlNgFreerateMethod>,
  /// Compress identical alignment columns into patterns (`--pat-comp`). The adaptive search and the difficulty
  /// prediction need it. Default: on.
  pub pattern_compression: Option<bool>,
  /// Likelihood kernel (`--site-repeats`, `--tip-inner`). Default: `site-repeats`.
  pub likelihood_kernel: Option<RaxmlNgKernel>,
  /// Per-rate scalers of the conditional likelihood vectors (`--rate-scalers`). Default: `auto`. RAxML-NG turns the
  /// scalers on above 2,000 sequences whatever the value, so `off` has no effect there, and they apply only to models
  /// with more than one rate category.
  pub rate_scalers: RaxmlNgRateScalers,
  /// Sequences that consist entirely of undetermined values (`--extra seq-allgap-*`). RAxML-NG fails on them by
  /// default; the default here is `keep`. With `remove`, the tree lacks the removed sequences.
  pub undetermined_sequences: RaxmlNgUndetermined,
  /// Duplicate sequences (`--extra seq-dup-*`). With `remove`, the tree lacks the removed sequences.
  pub duplicate_sequences: RaxmlNgDuplicates,
  /// Samples that RAxML-NG draws the tree from. The search ignores the outgroup (`--outgroup`). Empty: none.
  pub outgroup: Vec<String>,
}

impl RaxmlNgParams {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    self.model.validate()?;
    if let Some(trees) = self.difficulty_trees {
      check_range(
        "difficulty_trees",
        trees,
        RAXMLNG_DIFFICULTY_TREES_MIN,
        RAXMLNG_DIFFICULTY_TREES_MAX,
      )?;
    }
    self.topology.map_or(Ok(()), RaxmlNgTopology::validate)?;
    self.start_trees.map_or(Ok(()), RaxmlNgStartTrees::validate)?;
    positive("lh_epsilon", self.lh_epsilon)?;
    if let Some(epsilon) = self.lh_epsilon_triplet {
      check_finite("lh_epsilon_triplet", epsilon)?;
      check_min("lh_epsilon_triplet", epsilon, 0.0)?;
    }
    self.spr_radius.validate()?;
    self.spr_cutoff.map_or(Ok(()), RaxmlNgSprCutoff::validate)?;
    if let Some(length) = self.branch_length_min {
      check_finite("branch_length_min", length)?;
      check_min("branch_length_min", length, RAXMLNG_BRANCH_LENGTH_MIN)?;
    }
    positive("branch_length_max", self.branch_length_max)?;
    check_unique_names("outgroup", &self.outgroup)
  }

  pub fn library_input(&self) -> LibraryInput {
    let &Self {
      fast,
      topology,
      stop_rule,
      start_trees,
      difficulty_trees,
      parsimony_spr,
      parsimony_branch_lengths,
      lh_epsilon,
      lh_epsilon_triplet,
      spr_radius,
      spr_cutoff,
      branch_length_min,
      branch_length_max,
      branch_length_method,
      optimize_model,
      optimize_branches,
      freerate_method,
      pattern_compression,
      likelihood_kernel,
      rate_scalers,
      undetermined_sequences,
      duplicate_sequences,
      ..
    } = self;
    LibraryInput {
      model: self.model.model_string(),
      options: chain!(
        fast.then(|| o!("--fast")),
        topology.into_iter().flat_map(RaxmlNgTopology::options),
        flag("--tree", start_trees.map(RaxmlNgStartTrees::value)),
        flag("--pythia-trees", difficulty_trees),
        extra(parsimony_spr.map(|spr| if spr { "pars-spr" } else { "pars-nospr" })),
        extra(parsimony_branch_lengths.map(RaxmlNgStartBranchLengths::extra)),
        flag("--lh-epsilon", lh_epsilon.map(format_real)),
        flag("--stop-rule", stop_rule),
        flag("--lh-epsilon-triplet", lh_epsilon_triplet.map(format_real)),
        spr_radius.options(),
        spr_cutoff
          .into_iter()
          .flat_map(|cutoff| flag("--spr-cutoff", Some(cutoff.value()))),
        flag("--blmin", branch_length_min.map(format_real)),
        flag("--blmax", branch_length_max.map(format_real)),
        flag("--blopt", branch_length_method),
        flag("--opt-model", optimize_model.map(switch)),
        flag("--opt-branches", optimize_branches.map(switch)),
        flag("--opt-freerate", freerate_method),
        flag("--pat-comp", pattern_compression.map(switch)),
        likelihood_kernel.into_iter().flat_map(RaxmlNgKernel::options),
        rate_scalers.options(),
        extra(Some(undetermined_sequences.extra())),
        extra(Some(duplicate_sequences.extra())),
      )
      .collect_vec(),
      outgroup: outgroup("--outgroup", &self.outgroup),
    }
  }
}

/// Named set of parameter values of the `raxml-ng` method.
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
pub enum RaxmlNgPreset {
  /// The defaults of RAxML-NG: the adaptive search with a difficulty prediction and the `GTR+G4m` model.
  #[default]
  Default,
  /// The fast tree search of RAxML-NG (`--fast`).
  Fast,
}

/// Topology search of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgTopology {
  /// Adaptive search: the number of start trees and the search depth follow the predicted difficulty of the alignment
  /// (`adaptive`).
  #[default]
  Adaptive,
  /// Fast adaptive search with NNI moves and the KH-mult stop rule (`adafast`).
  AdaptiveFast {
    /// Log-likelihood gain threshold for continuing NNI rounds after the first 10 rounds, while interchanges continue
    /// (`--nni-tolerance`). Default: 1.0.
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    #[deser(skip_serializing_if = Option::is_none)]
    nni_tolerance: Option<f64>,
    /// Log-likelihood epsilon for local branch-length optimization during NNI moves (`--nni-epsilon`). Default: 10.
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    #[deser(skip_serializing_if = Option::is_none)]
    nni_epsilon: Option<f64>,
  },
  /// The simplified SPR search (`simplified`).
  Simplified,
  /// The classic SPR search (`classic`).
  Classic,
  /// NNI moves only (`nni`).
  Nni {
    /// Log-likelihood gain threshold for continuing NNI rounds after the first 10 rounds, while interchanges continue
    /// (`--nni-tolerance`). Default: 1.0.
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    #[deser(skip_serializing_if = Option::is_none)]
    tolerance: Option<f64>,
    /// Log-likelihood epsilon for local branch-length optimization during NNI moves (`--nni-epsilon`). Default: 10.
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    #[deser(skip_serializing_if = Option::is_none)]
    epsilon: Option<f64>,
  },
  /// SPR search with a random radius (`rbs`). Upstream never creates the random state that this search reads, so
  /// the search loops forever; the archive creates it from the request seed.
  Rbs,
  /// No search: the start tree with optimized parameters and branch lengths (`none`).
  None,
}

impl RaxmlNgTopology {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::AdaptiveFast {
        nni_tolerance,
        nni_epsilon,
      } => {
        positive("topology.nni_tolerance", nni_tolerance)?;
        positive("topology.nni_epsilon", nni_epsilon)
      },
      Self::Nni { tolerance, epsilon } => {
        positive("topology.tolerance", tolerance)?;
        positive("topology.epsilon", epsilon)
      },
      Self::Adaptive | Self::Simplified | Self::Classic | Self::Rbs | Self::None => Ok(()),
    }
  }

  fn options(self) -> Vec<String> {
    let (keyword, tolerance, epsilon) = match self {
      Self::Adaptive => ("adaptive", None, None),
      Self::AdaptiveFast {
        nni_tolerance,
        nni_epsilon,
      } => ("adafast", nni_tolerance, nni_epsilon),
      Self::Simplified => ("simplified", None, None),
      Self::Classic => ("classic", None, None),
      Self::Nni { tolerance, epsilon } => ("nni", tolerance, epsilon),
      Self::Rbs => ("rbs", None, None),
      Self::None => ("none", None, None),
    };
    chain!(
      flag("--opt-topology", Some(keyword)),
      flag("--nni-tolerance", tolerance.map(format_real)),
      flag("--nni-epsilon", epsilon.map(format_real)),
    )
    .collect_vec()
  }
}

/// Stop rule of the tree search of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, strum_macros::Display, JsonSchema, Serialize, Deserialize)]
#[strum(serialize_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgStopRule {
  /// No stop rule: the search ends when it finds no better tree.
  Off,
  /// Kishino-Hasegawa test.
  Kh,
  /// Kishino-Hasegawa test with multiple-testing correction.
  KhMult,
  /// Sampling-noise stopping criterion with RELL resampling.
  SnRell,
  /// Sampling-noise stopping criterion with a normal approximation.
  SnNormal,
}

/// Start trees of the tree search of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgStartTrees {
  /// The count that the difficulty prediction gives (`auto`), or 10 random and 10 parsimony trees without prediction
  /// (including when combined explicitly with `fast` unless `topology` is `adaptive-fast`).
  #[default]
  Auto,
  /// Given numbers of random and parsimony trees (`rand{n},pars{n}`).
  Counts(RaxmlNgStartTreeCounts),
}

impl RaxmlNgStartTrees {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Auto => Ok(()),
      Self::Counts(RaxmlNgStartTreeCounts { random, parsimony }) => {
        check_range("start_trees.random", random, 0, RAXMLNG_START_TREES_MAX)?;
        check_range("start_trees.parsimony", parsimony, 0, RAXMLNG_START_TREES_MAX)?;
        check_count("start_trees", random + parsimony, 1)
      },
    }
  }

  fn value(self) -> String {
    match self {
      Self::Auto => o!("auto"),
      Self::Counts(RaxmlNgStartTreeCounts { random, parsimony }) => chain!(
        (random > 0).then(|| format!("rand{{{random}}}")),
        (parsimony > 0).then(|| format!("pars{{{parsimony}}}")),
      )
      .join(","),
    }
  }
}

/// Numbers of random and parsimony start trees of RAxML-NG. At least one number is above 0.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct RaxmlNgStartTreeCounts {
  /// Number of random start trees (`rand{n}`). 0: none.
  #[default = 10]
  #[schemars(range(max = RAXMLNG_START_TREES_MAX))]
  pub random: usize,
  /// Number of parsimony start trees (`pars{n}`). 0: none.
  #[default = 10]
  #[schemars(range(max = RAXMLNG_START_TREES_MAX))]
  pub parsimony: usize,
}

/// Start branch lengths of the parsimony start trees of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgStartBranchLengths {
  /// Lengths derived from the parsimony score (`brlen-start-pars`).
  Parsimony,
  /// A fixed length for each branch (`brlen-start-fixed`).
  Fixed,
}

impl RaxmlNgStartBranchLengths {
  const fn extra(self) -> &'static str {
    match self {
      Self::Parsimony => "brlen-start-pars",
      Self::Fixed => "brlen-start-fixed",
    }
  }
}

/// Radius of the SPR moves of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgSprRadius {
  /// The radius that RAxML-NG detects.
  #[default]
  Auto,
  /// A fixed radius (`--spr-radius`).
  Fixed {
    /// Radius of the SPR moves.
    #[schemars(range(min = 1, max = LIBRARY_COUNT_MAX))]
    radius: usize,
  },
}

impl RaxmlNgSprRadius {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Auto => Ok(()),
      Self::Fixed { radius } => check_count("spr_radius.radius", radius, 1),
    }
  }

  fn options(self) -> Vec<String> {
    match self {
      Self::Auto => vec![],
      Self::Fixed { radius } => flag("--spr-radius", Some(radius)),
    }
  }
}

/// Subtree descent cutoff of the SPR moves of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgSprCutoff {
  /// No cutoff (`--spr-cutoff off`).
  Off,
  /// Cutoff multiplier (`--spr-cutoff`).
  Fixed {
    /// Multiplier of the mean log-likelihood decrease beyond which SPR stops descending into a subtree.
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    cutoff: f64,
  },
}

impl RaxmlNgSprCutoff {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Off => Ok(()),
      Self::Fixed { cutoff } => positive("spr_cutoff.cutoff", Some(cutoff)),
    }
  }

  fn value(self) -> String {
    match self {
      Self::Off => o!("off"),
      Self::Fixed { cutoff } => format_real(cutoff),
    }
  }
}

/// Branch length optimization of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, strum_macros::Display, JsonSchema, Serialize, Deserialize)]
#[strum(serialize_all = "snake_case")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgBranchLengthMethod {
  /// Newton-Raphson, fast variant.
  NrFast,
  /// Newton-Raphson, safe variant.
  NrSafe,
  /// Newton-Raphson of RAxML-NG 0.x, fast variant.
  NrOldfast,
  /// Newton-Raphson of RAxML-NG 0.x, safe variant.
  NrOldsafe,
  /// Newton-Raphson with a fallback to the safe variant.
  NrFallback,
  /// Newton-Raphson on all branches at once.
  NrGlobal,
}

/// Optimization of the FreeRate model of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, strum_macros::Display, JsonSchema, Serialize, Deserialize)]
#[strum(serialize_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgFreerateMethod {
  /// The method that RAxML-NG picks.
  Auto,
  /// Expectation-maximization with BFGS.
  EmBfgs,
  /// Expectation-maximization with Brent.
  EmBrent,
  /// L-BFGS-B.
  Lbfgsb,
}

/// Likelihood kernel of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgKernel {
  /// Skip the repeated computations of identical alignment subcolumns (`--site-repeats on`).
  SiteRepeats,
  /// Kernels for tip sequences that read states instead of vectors (`--tip-inner on`).
  TipInner,
  /// Neither site repeats nor tip-inner kernels.
  Plain,
}

impl RaxmlNgKernel {
  fn options(self) -> Vec<String> {
    let (site_repeats, tip_inner) = match self {
      Self::SiteRepeats => (true, false),
      Self::TipInner => (false, true),
      Self::Plain => (false, false),
    };
    chain!(
      flag("--site-repeats", Some(switch(site_repeats))),
      flag("--tip-inner", Some(switch(tip_inner))),
    )
    .collect_vec()
  }
}

/// Per-rate scalers of the conditional likelihood vectors of RAxML-NG.
#[derive(
  Clone, Copy, Debug, PartialEq, Eq, SmartDefault, strum_macros::Display, JsonSchema, Serialize, Deserialize,
)]
#[strum(serialize_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgRateScalers {
  /// Off up to 2,000 sequences, and RAxML-NG turns them on above.
  #[default]
  Auto,
  /// On (`--rate-scalers on`). They apply only to models with more than one rate category.
  On,
  /// Off (`--rate-scalers off`). RAxML-NG turns them on anyway above 2,000 sequences.
  Off,
}

impl RaxmlNgRateScalers {
  fn options(self) -> Vec<String> {
    match self {
      Self::Auto => vec![],
      Self::On | Self::Off => flag("--rate-scalers", Some(self)),
    }
  }
}

/// Sequences of RAxML-NG that consist entirely of undetermined values.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgUndetermined {
  /// Keep them in the tree (`seq-allgap-keep`).
  #[default]
  Keep,
  /// Remove them from the tree (`seq-allgap-remove`).
  Remove,
  /// Fail the build (`seq-allgap-error`).
  Error,
}

impl RaxmlNgUndetermined {
  const fn extra(self) -> &'static str {
    match self {
      Self::Keep => "seq-allgap-keep",
      Self::Remove => "seq-allgap-remove",
      Self::Error => "seq-allgap-error",
    }
  }
}

/// Duplicate sequences of RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgDuplicates {
  /// Keep them in the tree (`seq-dup-keep`).
  #[default]
  Keep,
  /// Search without the duplicates, then add them next to their twin (`seq-dup-regraft`).
  Regraft,
  /// Remove them from the tree (`seq-dup-remove`).
  Remove,
  /// Fail the build (`seq-dup-error`).
  Error,
}

impl RaxmlNgDuplicates {
  const fn extra(self) -> &'static str {
    match self {
      Self::Keep => "seq-dup-keep",
      Self::Regraft => "seq-dup-regraft",
      Self::Remove => "seq-dup-remove",
      Self::Error => "seq-dup-error",
    }
  }
}

fn positive(field: &'static str, value: Option<f64>) -> Result<(), InvalidBuildParam> {
  value.map_or(Ok(()), |value| {
    check_finite(field, value)?;
    check_above(field, value, 0.0)
  })
}

fn extra(value: Option<&'static str>) -> Vec<String> {
  flag("--extra", value)
}

fn switch(value: bool) -> &'static str {
  if value { "on" } else { "off" }
}
