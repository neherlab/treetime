use crate::build::library_params::fasttree::{FasttreeModel, FasttreeRates};
use crate::build::library_params::input::{
  LIBRARY_COUNT_MAX, LibraryInput, check_count, check_finite, check_range, flag,
};
use crate::build::params::{InvalidBuildParam, check_max, check_min};
use crate::build::resolve::ParamArgs;
use crate::o;
use deser::{Deserialize, Serialize};
use itertools::{Itertools, chain};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use strum_macros::VariantNames;
use treetime_schema::skip_serializing_optionals;

pub const VERYFASTTREE_GTR_MIN: f64 = 1e-5;
pub const VERYFASTTREE_CLOSE_MAX: f64 = 1.0;
pub const VERYFASTTREE_SPR_LENGTH_MAX: i32 = 1000;
pub const VERYFASTTREE_ML_ACCURACY_MIN: usize = 1;
pub const VERYFASTTREE_THREADS_LEVEL_MAX: usize = 4;
pub const VERYFASTTREE_PARTITIONING_WINDOW_MIN: usize = 10;

/// Settings of the `veryfasttree` method: the approximately-maximum-likelihood tree search of VeryFastTree, a parallel
/// reimplementation of FastTree, without support values. Each field left out takes the default of VeryFastTree, which
/// the field names.
#[derive(Clone, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(deny_unknown_fields, skip_serializing_optionals)]
pub struct VeryfasttreeParams {
  /// Nucleotide substitution model.
  pub model: FasttreeModel,
  /// Rate variation across sites.
  pub rates: FasttreeRates,
  /// Floating-point precision of the search (`-double-precision`). Single precision sets the lower bound of
  /// maximum-likelihood branch-length optimization to 5e-4 (5e-9 in double precision); `maximum_likelihood: off` keeps
  /// minimum-evolution lengths, and `gamma` can rescale ML lengths afterwards.
  pub precision: VeryfasttreePrecision,
  /// Fixed GTR rates (`-gtrrates`). Implies the GTR model, and the frequencies then stay fixed at 0.25 unless
  /// `gtr_frequencies` is given. Default: with the GTR model, VeryFastTree estimates the rates.
  pub gtr_rates: Option<VeryfasttreeGtrRates>,
  /// Fixed base frequencies (`-gtrfreq`). Implies the GTR model. Default: the frequencies are 0.25 with fixed
  /// `gtr_rates`, and estimated with the GTR model alone. The parser of VeryFastTree 4.0.5 sums the first 4 GTR rates
  /// in place of the frequencies and fails unless that sum is within 0.01 of 1, so the option works only together with
  /// fixed GTR rates whose first 4 values sum to 1.
  pub gtr_frequencies: Option<VeryfasttreeFrequencies>,
  /// Neighbor joining.
  pub neighbor_joining: VeryfasttreeNeighborJoining,
  /// Weights of the joins (`-nj`, `-bionj`). Default: the weighting of VeryFastTree.
  pub join_weighting: Option<VeryfasttreeJoinWeighting>,
  /// Distances between sequences.
  pub distance: VeryfasttreeDistance,
  /// Pseudocount weight for sequences with little overlap (`-pseudo`). Default: 0.
  #[schemars(range(min = 0.0))]
  pub pseudocount_weight: Option<f64>,
  /// Minimum-evolution NNI and SPR moves.
  pub minimum_evolution: VeryfasttreeMinimumEvolution,
  /// Do not skip the unchanged subtrees in the NNI moves (`-slownni`).
  pub slow_nni: bool,
  /// Maximum-likelihood NNI moves and branch lengths.
  pub maximum_likelihood: VeryfasttreeMaximumLikelihood,
  /// Parallelization mode of the archive with several threads (`-threads-mode`).
  pub threads_mode: VeryfasttreeThreadsMode,
  /// Degree of parallelization (`-threads-level`). Level 4 runs the SPR moves like level 3, because the archive leaves
  /// out the parallel SPR pass of upstream, which never did its work. No effect with 1 thread. Default: 3.
  #[schemars(range(min = 0, max = VERYFASTTREE_THREADS_LEVEL_MAX))]
  pub threads_level: Option<usize>,
  /// Partitioning tendency window of the threads (`-threads-ptw`). No effect with 1 thread. Default: 50.
  #[schemars(range(min = VERYFASTTREE_PARTITIONING_WINDOW_MIN, max = LIBRARY_COUNT_MAX))]
  pub partitioning_window: Option<usize>,
  /// Implementation of the exponential function (`-fastexp`). Default: `libm-double`.
  pub exp: Option<VeryfasttreeExp>,
}

impl VeryfasttreeParams {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    self.rates.validate("rates.categories")?;
    self.gtr_rates.map_or(Ok(()), VeryfasttreeGtrRates::validate)?;
    self.gtr_frequencies.map_or(Ok(()), VeryfasttreeFrequencies::validate)?;
    self.neighbor_joining.validate()?;
    if let Some(weight) = self.pseudocount_weight {
      check_finite("pseudocount_weight", weight)?;
      check_min("pseudocount_weight", weight, 0.0)?;
    }
    self.minimum_evolution.validate()?;
    self.maximum_likelihood.validate()?;
    if let Some(level) = self.threads_level {
      check_range("threads_level", level, 0, VERYFASTTREE_THREADS_LEVEL_MAX)?;
    }
    if let Some(window) = self.partitioning_window {
      check_range(
        "partitioning_window",
        window,
        VERYFASTTREE_PARTITIONING_WINDOW_MIN,
        LIBRARY_COUNT_MAX,
      )?;
    }
    Ok(())
  }

  pub fn library_input(&self) -> LibraryInput {
    let &Self {
      model,
      rates,
      precision,
      gtr_rates,
      gtr_frequencies,
      neighbor_joining,
      join_weighting,
      distance,
      pseudocount_weight,
      minimum_evolution,
      slow_nni,
      maximum_likelihood,
      threads_mode,
      threads_level,
      partitioning_window,
      exp,
    } = self;
    LibraryInput {
      model: String::new(),
      options: chain!(
        [o!("-nt"), o!("-nosupport")],
        model.options(),
        rates.options(),
        precision.options(),
        gtr_rates.into_iter().flat_map(VeryfasttreeGtrRates::options),
        gtr_frequencies.into_iter().flat_map(VeryfasttreeFrequencies::options),
        neighbor_joining.options(),
        join_weighting.map(VeryfasttreeJoinWeighting::option),
        distance.options(),
        flag("-pseudo", pseudocount_weight),
        minimum_evolution.options(),
        slow_nni.then(|| o!("-slownni")),
        maximum_likelihood.options(),
        flag("-threads-mode", Some(threads_mode.value())),
        flag("-threads-level", threads_level),
        flag("-threads-ptw", partitioning_window),
        flag("-fastexp", exp.map(VeryfasttreeExp::value)),
      )
      .collect_vec(),
      outgroup: None,
    }
  }
}

/// Parameters of the `veryfasttree` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct VeryfasttreeArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<VeryfasttreePreset>,
  /// Nucleotide substitution model.
  pub model: Option<FasttreeModel>,
  /// Rate variation across sites.
  pub rates: Option<FasttreeRates>,
  /// Floating-point precision of the search (`-double-precision`). Single precision sets the lower bound of
  /// maximum-likelihood branch-length optimization to 5e-4 (5e-9 in double precision); `maximum_likelihood: off` keeps
  /// minimum-evolution lengths, and `gamma` can rescale ML lengths afterwards.
  pub precision: Option<VeryfasttreePrecision>,
  /// Fixed GTR rates (`-gtrrates`). Implies the GTR model, and the frequencies then stay fixed at 0.25 unless
  /// `gtr_frequencies` is given. Default: with the GTR model, VeryFastTree estimates the rates.
  pub gtr_rates: Option<VeryfasttreeGtrRates>,
  /// Fixed base frequencies (`-gtrfreq`). Implies the GTR model. Default: the frequencies are 0.25 with fixed
  /// `gtr_rates`, and estimated with the GTR model alone. The parser of VeryFastTree 4.0.5 sums the first 4 GTR rates
  /// in place of the frequencies and fails unless that sum is within 0.01 of 1, so the option works only together with
  /// fixed GTR rates whose first 4 values sum to 1.
  pub gtr_frequencies: Option<VeryfasttreeFrequencies>,
  /// Neighbor joining.
  pub neighbor_joining: Option<VeryfasttreeNeighborJoining>,
  /// Weights of the joins (`-nj`, `-bionj`). Default: the weighting of VeryFastTree.
  pub join_weighting: Option<VeryfasttreeJoinWeighting>,
  /// Distances between sequences.
  pub distance: Option<VeryfasttreeDistance>,
  /// Pseudocount weight for sequences with little overlap (`-pseudo`). Default: 0.
  #[schemars(range(min = 0.0))]
  pub pseudocount_weight: Option<f64>,
  /// Minimum-evolution NNI and SPR moves.
  pub minimum_evolution: Option<VeryfasttreeMinimumEvolution>,
  /// Do not skip the unchanged subtrees in the NNI moves (`-slownni`).
  pub slow_nni: Option<bool>,
  /// Maximum-likelihood NNI moves and branch lengths.
  pub maximum_likelihood: Option<VeryfasttreeMaximumLikelihood>,
  /// Parallelization mode of the archive with several threads (`-threads-mode`).
  pub threads_mode: Option<VeryfasttreeThreadsMode>,
  /// Degree of parallelization (`-threads-level`). Level 4 runs the SPR moves like level 3, because the archive leaves
  /// out the parallel SPR pass of upstream, which never did its work. No effect with 1 thread. Default: 3.
  #[schemars(range(min = 0, max = VERYFASTTREE_THREADS_LEVEL_MAX))]
  pub threads_level: Option<usize>,
  /// Partitioning tendency window of the threads (`-threads-ptw`). No effect with 1 thread. Default: 50.
  #[schemars(range(min = VERYFASTTREE_PARTITIONING_WINDOW_MIN, max = LIBRARY_COUNT_MAX))]
  pub partitioning_window: Option<usize>,
  /// Implementation of the exponential function (`-fastexp`). Default: `libm-double`.
  pub exp: Option<VeryfasttreeExp>,
}

impl ParamArgs for VeryfasttreeArgs {
  type Params = VeryfasttreeParams;
  type Preset = VeryfasttreePreset;

  fn preset(&self) -> Option<VeryfasttreePreset> {
    self.preset
  }

  fn preset_args(preset: VeryfasttreePreset) -> Self {
    match preset {
      VeryfasttreePreset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: VeryfasttreeParams) -> VeryfasttreeParams {
    let Self {
      preset: _,
      model,
      rates,
      precision,
      gtr_rates,
      gtr_frequencies,
      neighbor_joining,
      join_weighting,
      distance,
      pseudocount_weight,
      minimum_evolution,
      slow_nni,
      maximum_likelihood,
      threads_mode,
      threads_level,
      partitioning_window,
      exp,
    } = *self;
    VeryfasttreeParams {
      model: model.unwrap_or(params.model),
      rates: rates.unwrap_or(params.rates),
      precision: precision.unwrap_or(params.precision),
      gtr_rates: gtr_rates.or(params.gtr_rates),
      gtr_frequencies: gtr_frequencies.or(params.gtr_frequencies),
      neighbor_joining: neighbor_joining.unwrap_or(params.neighbor_joining),
      join_weighting: join_weighting.or(params.join_weighting),
      distance: distance.unwrap_or(params.distance),
      pseudocount_weight: pseudocount_weight.or(params.pseudocount_weight),
      minimum_evolution: minimum_evolution.unwrap_or(params.minimum_evolution),
      slow_nni: slow_nni.unwrap_or(params.slow_nni),
      maximum_likelihood: maximum_likelihood.unwrap_or(params.maximum_likelihood),
      threads_mode: threads_mode.unwrap_or(params.threads_mode),
      threads_level: threads_level.or(params.threads_level),
      partitioning_window: partitioning_window.or(params.partitioning_window),
      exp: exp.or(params.exp),
    }
  }
}

/// Named set of parameter values of the `veryfasttree` method.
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
pub enum VeryfasttreePreset {
  /// The nucleotide defaults of VeryFastTree in double precision: the Jukes-Cantor model with 20 CAT rate categories.
  #[default]
  Default,
}

/// Floating-point precision of VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum VeryfasttreePrecision {
  /// Double precision (`-double-precision`).
  #[default]
  Double,
  /// Single precision, which sets the lower bound of maximum-likelihood branch-length optimization to 5e-4
  /// (`maximum_likelihood: off` keeps minimum-evolution lengths, and `gamma` can rescale ML lengths afterwards).
  Single,
}

impl VeryfasttreePrecision {
  fn options(self) -> Option<String> {
    match self {
      Self::Double => Some(o!("-double-precision")),
      Self::Single => None,
    }
  }
}

/// Fixed rates of the GTR model of VeryFastTree, in the order of the substitutions A-C, A-G, A-T, C-G, C-T, G-T.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct VeryfasttreeGtrRates {
  /// Rate of A-C.
  #[default = 1.0]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub ac: f64,
  /// Rate of A-G.
  #[default = 1.0]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub ag: f64,
  /// Rate of A-T.
  #[default = 1.0]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub at: f64,
  /// Rate of C-G.
  #[default = 1.0]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub cg: f64,
  /// Rate of C-T.
  #[default = 1.0]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub ct: f64,
  /// Rate of G-T.
  #[default = 1.0]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub gt: f64,
}

impl VeryfasttreeGtrRates {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    let Self { ac, ag, at, cg, ct, gt } = self;
    [ac, ag, at, cg, ct, gt].into_iter().try_for_each(|rate| {
      check_finite("gtr_rates", rate)?;
      check_min("gtr_rates", rate, VERYFASTTREE_GTR_MIN)
    })
  }

  fn options(self) -> Vec<String> {
    let Self { ac, ag, at, cg, ct, gt } = self;
    chain!([o!("-gtrrates")], [ac, ag, at, cg, ct, gt].map(|rate| rate.to_string())).collect_vec()
  }
}

/// Fixed base frequencies of the GTR model of VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct VeryfasttreeFrequencies {
  /// Frequency of A.
  #[default = 0.25]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub a: f64,
  /// Frequency of C.
  #[default = 0.25]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub c: f64,
  /// Frequency of G.
  #[default = 0.25]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub g: f64,
  /// Frequency of T.
  #[default = 0.25]
  #[schemars(range(min = VERYFASTTREE_GTR_MIN))]
  pub t: f64,
}

impl VeryfasttreeFrequencies {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    let Self { a, c, g, t } = self;
    [a, c, g, t].into_iter().try_for_each(|frequency| {
      check_finite("gtr_frequencies", frequency)?;
      check_min("gtr_frequencies", frequency, VERYFASTTREE_GTR_MIN)
    })
  }

  fn options(self) -> Vec<String> {
    let Self { a, c, g, t } = self;
    chain!([o!("-gtrfreq")], [a, c, g, t].map(|frequency| frequency.to_string())).collect_vec()
  }
}

/// Neighbor joining of VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum VeryfasttreeNeighborJoining {
  /// Exhaustive search for the best join (`-slow`). VeryFastTree logs each join.
  Exhaustive,
  /// No top-hits heuristic (`-notop`).
  VisibleSet,
  /// The top-hits heuristic of VeryFastTree.
  #[default]
  TopHits(VeryfasttreeTopHits),
}

impl VeryfasttreeNeighborJoining {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Exhaustive | Self::VisibleSet => Ok(()),
      Self::TopHits(hits) => hits.validate(),
    }
  }

  fn options(self) -> Vec<String> {
    match self {
      Self::Exhaustive => vec![o!("-slow")],
      Self::VisibleSet => vec![o!("-notop")],
      Self::TopHits(hits) => hits.options(),
    }
  }
}

/// Settings of the top-hits heuristic of VeryFastTree. Each field left out takes the default of VeryFastTree.
#[derive(Clone, Copy, Debug, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct VeryfasttreeTopHits {
  /// Speed up the joins and save memory, for alignments of more than 50,000 sequences (`-fastest`). It sets the
  /// refresh fraction to 0.5 and turns the second-level top hits on.
  pub fastest: bool,
  /// Size of the top-hit list as a multiple of the square root of the sequence count (`-topm`). A value of 0 or
  /// below turns the heuristic off. Default: 1.
  pub multiplier: Option<f64>,
  /// Close-neighbor heuristic (`-close`). VeryFastTree 4.0.5 rejects every value: its parser checks the value before
  /// it reads it.
  #[schemars(range(min = 0.0, max = VERYFASTTREE_CLOSE_MAX))]
  pub close: Option<f64>,
  /// Fraction of the top-hit list below which VeryFastTree refreshes it (`-refresh`). The parser checks the previous
  /// value, so it accepts any value unless the heuristic is off. Default: 0.8.
  pub refresh: Option<f64>,
  /// Second-level top hits (`-2nd`, `-no2nd`). Default: off; the search ignores them with more than 1 thread, and
  /// `fastest` turns them on.
  pub second_level: Option<bool>,
}

impl VeryfasttreeTopHits {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    let Self {
      multiplier,
      close,
      refresh,
      ..
    } = self;
    if let Some(multiplier) = multiplier {
      check_finite("neighbor_joining.multiplier", multiplier)?;
    }
    if let Some(close) = close {
      check_finite("neighbor_joining.close", close)?;
      check_min("neighbor_joining.close", close, 0.0)?;
      check_max("neighbor_joining.close", close, VERYFASTTREE_CLOSE_MAX)?;
    }
    if let Some(refresh) = refresh {
      check_finite("neighbor_joining.refresh", refresh)?;
    }
    Ok(())
  }

  fn options(self) -> Vec<String> {
    let Self {
      fastest,
      multiplier,
      close,
      refresh,
      second_level,
    } = self;
    chain!(
      fastest.then(|| o!("-fastest")),
      flag("-topm", multiplier),
      flag("-close", close),
      flag("-refresh", refresh),
      second_level.map(|enabled| if enabled { o!("-2nd") } else { o!("-no2nd") }),
    )
    .collect_vec()
  }
}

/// Weights of the joins of VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum VeryfasttreeJoinWeighting {
  /// Unweighted joins (`-nj`).
  Nj,
  /// Weighted joins (`-bionj`).
  Bionj,
}

impl VeryfasttreeJoinWeighting {
  fn option(self) -> String {
    match self {
      Self::Nj => o!("-nj"),
      Self::Bionj => o!("-bionj"),
    }
  }
}

/// Distances between sequences in VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum VeryfasttreeDistance {
  /// Jukes-Cantor corrected distances.
  #[default]
  JukesCantor,
  /// Uncorrected distances: the share of differing sites (`-rawdist`).
  Uncorrected,
}

impl VeryfasttreeDistance {
  fn options(self) -> Option<String> {
    match self {
      Self::JukesCantor => None,
      Self::Uncorrected => Some(o!("-rawdist")),
    }
  }
}

/// Minimum-evolution NNI and SPR moves of VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum VeryfasttreeMinimumEvolution {
  /// No minimum-evolution moves (`-nome`).
  Off,
  /// Minimum-evolution moves.
  #[default]
  On(VeryfasttreeMinimumEvolutionMoves),
}

impl VeryfasttreeMinimumEvolution {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Off => Ok(()),
      Self::On(VeryfasttreeMinimumEvolutionMoves { spr_length, .. }) => spr_length.map_or(Ok(()), |length| {
        check_max("minimum_evolution.spr_length", length, VERYFASTTREE_SPR_LENGTH_MAX)
      }),
    }
  }

  fn options(self) -> Vec<String> {
    match self {
      Self::Off => vec![o!("-nome")],
      Self::On(VeryfasttreeMinimumEvolutionMoves {
        nni_rounds,
        spr_rounds,
        spr_length,
      }) => chain!(
        flag("-nni", nni_rounds),
        flag("-spr", spr_rounds),
        flag("-sprlength", spr_length)
      )
      .collect_vec(),
    }
  }
}

/// Rounds of the minimum-evolution moves of VeryFastTree. Each field left out takes the default of VeryFastTree.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct VeryfasttreeMinimumEvolutionMoves {
  /// Rounds of NNI moves (`-nni`). -1: 4 times the base-2 logarithm of the number of unique sequences. Another value
  /// below 1: no NNI moves, and 0 also turns the SPR moves off. Default: the rounds of VeryFastTree.
  pub nni_rounds: Option<i32>,
  /// Rounds of SPR moves (`-spr`). A value below 1: no SPR moves. Default: 2.
  pub spr_rounds: Option<i32>,
  /// Longest SPR move (`-sprlength`). A value below 1: no SPR moves. The archive stops at 1000, because the memory of
  /// VeryFastTree grows with it. Default: 10.
  #[schemars(range(max = VERYFASTTREE_SPR_LENGTH_MAX))]
  pub spr_length: Option<i32>,
}

/// Maximum-likelihood moves of VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum VeryfasttreeMaximumLikelihood {
  /// No maximum-likelihood moves and no maximum-likelihood branch lengths (`-noml`).
  Off,
  /// Maximum-likelihood branch lengths without NNI moves (`-mllen`).
  Lengths,
  /// Maximum-likelihood NNI moves.
  #[default]
  Nni(VeryfasttreeMlNni),
}

impl VeryfasttreeMaximumLikelihood {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Off | Self::Lengths => Ok(()),
      Self::Nni(VeryfasttreeMlNni { accuracy, .. }) => accuracy.map_or(Ok(()), |accuracy| {
        check_count("maximum_likelihood.accuracy", accuracy, VERYFASTTREE_ML_ACCURACY_MIN)
      }),
    }
  }

  fn options(self) -> Vec<String> {
    match self {
      Self::Off => vec![o!("-noml")],
      Self::Lengths => vec![o!("-mllen")],
      Self::Nni(VeryfasttreeMlNni { rounds, accuracy }) => {
        chain!(flag("-mlnni", rounds), flag("-mlacc", accuracy)).collect_vec()
      },
    }
  }
}

/// Maximum-likelihood NNI moves of VeryFastTree. Each field left out takes the default of VeryFastTree.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct VeryfasttreeMlNni {
  /// Rounds of NNI moves (`-mlnni`). -1: 2 times the base-2 logarithm of the number of unique sequences. Another
  /// value below 1: no NNI moves. Default: the rounds of VeryFastTree.
  pub rounds: Option<i32>,
  /// Optimization rounds of the 5 branches around each NNI (`-mlacc`). Default: 1.
  #[schemars(range(min = VERYFASTTREE_ML_ACCURACY_MIN, max = LIBRARY_COUNT_MAX))]
  pub accuracy: Option<usize>,
}

/// Parallelization mode of VeryFastTree with several threads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum VeryfasttreeThreadsMode {
  /// The same tree for the same input, thread count, target, and CPU (`-threads-mode 1`).
  #[default]
  Deterministic,
  /// Faster parallelization that can give another tree on each call (`-threads-mode 0`).
  Fast,
}

impl VeryfasttreeThreadsMode {
  const fn value(self) -> u8 {
    match self {
      Self::Deterministic => 1,
      Self::Fast => 0,
    }
  }
}

/// Implementation of the exponential function of VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum VeryfasttreeExp {
  /// Double precision function of the math library (`-fastexp 0`).
  LibmDouble,
  /// Single precision function of the math library (`-fastexp 1`).
  LibmSingle,
  /// Fast approximation in double precision, without range clamping (`-fastexp 2`).
  #[schemars(rename = "fast-2")]
  #[deser(rename = "fast-2")]
  Fast2,
  /// Fast approximation in single precision, without range clamping (`-fastexp 3`).
  #[schemars(rename = "fast-3")]
  #[deser(rename = "fast-3")]
  Fast3,
}

impl VeryfasttreeExp {
  const fn value(self) -> u8 {
    match self {
      Self::LibmDouble => 0,
      Self::LibmSingle => 1,
      Self::Fast2 => 2,
      Self::Fast3 => 3,
    }
  }
}
