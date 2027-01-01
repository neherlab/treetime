use crate::build::pipeline::{BuildParams, RefineParams, SampleOrder, Start};
use crate::build::rebuild::RebuildParams;
use crate::build::resolve::ParamArgs;
use derive_more::{Display, Error};
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::cmp::Ordering;
use std::fmt;
use strum_macros::VariantNames;
use treetime_schema::skip_serializing_optionals;
use treetime_utils::cast::{ToF64Exact, f64_to_usize_saturating};

/// Scoring criterion used during native parsimony refinement rounds (Pass 2+).
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum ParsimonyScoring {
  /// Standard unweighted Fitch parsimony.
  #[default]
  Uniform,
  /// Empirical directed profile-ML substitution and concave branch-length costs compiled once
  /// after initial placement.
  ProfiledDirected,
  /// Reversible GTR profile-ML control compiled via `infer_gtr_group` after initial placement.
  ProfiledGtr,
}

/// Ancestral-state refresh strategy between refinement rounds.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RefreshMode {
  /// Unweighted Fitch refresh (guarded by `(score, parsimony)` when profiled scoring is active).
  #[default]
  Fitch,
}

pub const BATCH_SIZE_MIN: usize = 1;
pub const REBUILD_MAX_LEAVES_MIN: usize = 3;
pub const REBUILD_ORDERS_MIN: usize = 1;
pub const TOP_HITS_FACTOR_MIN: f64 = 0.1;
pub const TOP_HITS_FACTOR_MAX: f64 = 10.0;

/// Parameters of the `native-parsimony` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct NativeParsimonyArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<NativePreset>,
  /// Order in which the samples join the tree.
  pub order: Option<PlacementOrder>,
  /// Number of samples placed at once against the same tree. A sample whose position changed while its batch joined
  /// the tree is placed again.
  #[schemars(range(min = BATCH_SIZE_MIN))]
  pub batch_size: Option<usize>,
  /// Maximum number of refinement rounds. The refinement stops after the first round that does not lower the
  /// parsimony score.
  pub spr_rounds: Option<usize>,
  /// Reconstruct the ancestral states with Fitch's algorithm before each refinement round and after the last.
  pub fitch_refresh: Option<bool>,
  /// Radius, in branches, of the subtree around each internal node that each refinement round builds again from its
  /// leaves. 0 rebuilds no subtree.
  pub rebuild_radius: Option<usize>,
  /// Largest number of leaves of a subtree that a refinement round builds again; larger subtrees stay unchanged.
  #[schemars(range(min = REBUILD_MAX_LEAVES_MIN))]
  pub rebuild_max_leaves: Option<usize>,
  /// Number of leaf orders that each local rebuild tries: the order of the leaves, then random orders. The rebuild
  /// keeps the subtree with the lowest parsimony score.
  #[schemars(range(min = REBUILD_ORDERS_MIN))]
  pub rebuild_orders: Option<usize>,
  /// Scoring criterion used during refinement rounds (initial placement is always unweighted).
  pub scoring: Option<ParsimonyScoring>,
  /// Carve empirically discovered within-partition hypervariable sites into their own partition
  /// before compiling profiled refinement costs.
  pub hypervariable_partition: Option<bool>,
  /// Reroot the initial placement tree by minimum root-to-tip variance (`min-dev`) before the
  /// first ancestral refresh and cost compilation.
  pub reroot_before_refine: Option<bool>,
  /// Ancestral-state refresh strategy between refinement rounds.
  pub refresh_mode: Option<RefreshMode>,
}

impl ParamArgs for NativeParsimonyArgs {
  type Params = NativeParsimonyParams;
  type Preset = NativePreset;

  fn preset(&self) -> Option<NativePreset> {
    self.preset
  }

  fn preset_args(preset: NativePreset) -> Self {
    match preset {
      NativePreset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: NativeParsimonyParams) -> NativeParsimonyParams {
    let Self {
      preset: _,
      order,
      batch_size,
      spr_rounds,
      fitch_refresh,
      rebuild_radius,
      rebuild_max_leaves,
      rebuild_orders,
      scoring,
      hypervariable_partition,
      reroot_before_refine,
      refresh_mode,
    } = *self;
    NativeParsimonyParams {
      order: order.unwrap_or(params.order),
      batch_size: batch_size.unwrap_or(params.batch_size),
      spr_rounds: spr_rounds.unwrap_or(params.spr_rounds),
      fitch_refresh: fitch_refresh.unwrap_or(params.fitch_refresh),
      rebuild_radius: rebuild_radius.unwrap_or(params.rebuild_radius),
      rebuild_max_leaves: rebuild_max_leaves.unwrap_or(params.rebuild_max_leaves),
      rebuild_orders: rebuild_orders.unwrap_or(params.rebuild_orders),
      scoring: scoring.unwrap_or(params.scoring),
      hypervariable_partition: hypervariable_partition.unwrap_or(params.hypervariable_partition),
      reroot_before_refine: reroot_before_refine.unwrap_or(params.reroot_before_refine),
      refresh_mode: refresh_mode.unwrap_or(params.refresh_mode),
    }
  }
}

/// Settings of the `native-parsimony` method: places the samples one by one at their most parsimonious position, then
/// refines the tree by subtree pruning and regrafting (SPR) and local rebuilds.
#[derive(Clone, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct NativeParsimonyParams {
  /// Order in which the samples join the tree.
  pub order: PlacementOrder,
  /// Number of samples placed at once against the same tree. A sample whose position changed while its batch joined
  /// the tree is placed again.
  #[default = 64]
  #[schemars(range(min = BATCH_SIZE_MIN))]
  pub batch_size: usize,
  /// Maximum number of refinement rounds. The refinement stops after the first round that does not lower the
  /// parsimony score.
  #[default = 10]
  pub spr_rounds: usize,
  /// Reconstruct the ancestral states with Fitch's algorithm before each refinement round and after the last.
  #[default = true]
  pub fitch_refresh: bool,
  /// Radius, in branches, of the subtree around each internal node that each refinement round builds again from its
  /// leaves. 0 rebuilds no subtree.
  #[default = 3]
  pub rebuild_radius: usize,
  /// Largest number of leaves of a subtree that a refinement round builds again; larger subtrees stay unchanged.
  #[default = 24]
  #[schemars(range(min = REBUILD_MAX_LEAVES_MIN))]
  pub rebuild_max_leaves: usize,
  /// Number of leaf orders that each local rebuild tries: the order of the leaves, then random orders. The rebuild
  /// keeps the subtree with the lowest parsimony score.
  #[default = 4]
  #[schemars(range(min = REBUILD_ORDERS_MIN))]
  pub rebuild_orders: usize,
  /// Scoring criterion used during refinement rounds (initial placement is always unweighted).
  #[deser(default)]
  pub scoring: ParsimonyScoring,
  /// Carve empirically discovered within-partition hypervariable sites into their own partition
  /// before compiling profiled refinement costs.
  #[default = false]
  #[deser(default)]
  pub hypervariable_partition: bool,
  /// Reroot the initial placement tree by minimum root-to-tip variance (`min-dev`) before the
  /// first ancestral refresh and cost compilation.
  #[default = false]
  #[deser(default)]
  pub reroot_before_refine: bool,
  /// Ancestral-state refresh strategy between refinement rounds.
  #[deser(default)]
  pub refresh_mode: RefreshMode,
}

impl NativeParsimonyParams {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    check_min("batch_size", self.batch_size, BATCH_SIZE_MIN)?;
    check_refine(self.rebuild_max_leaves, self.rebuild_orders)
  }

  pub(crate) fn build_params(&self, seed: u64) -> BuildParams {
    let order = match self.order {
      PlacementOrder::Random => SampleOrder::Random { seed },
      PlacementOrder::Input => SampleOrder::Input,
      PlacementOrder::FewestMissingFirst => SampleOrder::FewestMissingFirst,
    };
    BuildParams {
      start: Start::Placement {
        order,
        batch_size: self.batch_size,
      },
      refine: RefineParams {
        spr_rounds: self.spr_rounds,
        fitch_refresh: self.fitch_refresh,
        rebuild: (self.rebuild_radius > 0).then_some(RebuildParams {
          radius: self.rebuild_radius,
          max_leaves: self.rebuild_max_leaves,
          orders: self.rebuild_orders,
          seed,
        }),
        scoring: self.scoring,
        hypervariable_partition: self.hypervariable_partition,
        reroot_before_refine: self.reroot_before_refine,
        refresh_mode: self.refresh_mode,
      },
    }
  }
}

/// Parameters of the `native-nj` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct NativeNjArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<NativePreset>,
  /// Size of the list of candidate partners that neighbor joining keeps for each node, as a multiple of the square
  /// root of the number of samples (the top hits of FastTree).
  #[schemars(range(min = TOP_HITS_FACTOR_MIN, max = TOP_HITS_FACTOR_MAX))]
  pub top_hits_factor: Option<f64>,
  /// Maximum number of refinement rounds. The refinement stops after the first round that does not lower the
  /// parsimony score.
  pub spr_rounds: Option<usize>,
  /// Reconstruct the ancestral states with Fitch's algorithm before each refinement round and after the last.
  pub fitch_refresh: Option<bool>,
  /// Radius, in branches, of the subtree around each internal node that each refinement round builds again from its
  /// leaves. 0 rebuilds no subtree.
  pub rebuild_radius: Option<usize>,
  /// Largest number of leaves of a subtree that a refinement round builds again; larger subtrees stay unchanged.
  #[schemars(range(min = REBUILD_MAX_LEAVES_MIN))]
  pub rebuild_max_leaves: Option<usize>,
  /// Number of leaf orders that each local rebuild tries: the order of the leaves, then random orders. The rebuild
  /// keeps the subtree with the lowest parsimony score.
  #[schemars(range(min = REBUILD_ORDERS_MIN))]
  pub rebuild_orders: Option<usize>,
}

impl ParamArgs for NativeNjArgs {
  type Params = NativeNjParams;
  type Preset = NativePreset;

  fn preset(&self) -> Option<NativePreset> {
    self.preset
  }

  fn preset_args(preset: NativePreset) -> Self {
    match preset {
      NativePreset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: NativeNjParams) -> NativeNjParams {
    let Self {
      preset: _,
      top_hits_factor,
      spr_rounds,
      fitch_refresh,
      rebuild_radius,
      rebuild_max_leaves,
      rebuild_orders,
    } = *self;
    NativeNjParams {
      top_hits_factor: top_hits_factor.unwrap_or(params.top_hits_factor),
      spr_rounds: spr_rounds.unwrap_or(params.spr_rounds),
      fitch_refresh: fitch_refresh.unwrap_or(params.fitch_refresh),
      rebuild_radius: rebuild_radius.unwrap_or(params.rebuild_radius),
      rebuild_max_leaves: rebuild_max_leaves.unwrap_or(params.rebuild_max_leaves),
      rebuild_orders: rebuild_orders.unwrap_or(params.rebuild_orders),
    }
  }
}

/// Settings of the `native-nj` method: builds a starting tree by neighbor joining on Jukes-Cantor distances, then
/// refines it as `native-parsimony` does.
#[derive(Clone, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct NativeNjParams {
  /// Size of the list of candidate partners that neighbor joining keeps for each node, as a multiple of the square
  /// root of the number of samples (the top hits of FastTree).
  #[default = 1.0]
  #[schemars(range(min = TOP_HITS_FACTOR_MIN, max = TOP_HITS_FACTOR_MAX))]
  pub top_hits_factor: f64,
  /// Maximum number of refinement rounds. The refinement stops after the first round that does not lower the
  /// parsimony score.
  #[default = 10]
  pub spr_rounds: usize,
  /// Reconstruct the ancestral states with Fitch's algorithm before each refinement round and after the last.
  #[default = true]
  pub fitch_refresh: bool,
  /// Radius, in branches, of the subtree around each internal node that each refinement round builds again from its
  /// leaves. 0 rebuilds no subtree.
  #[default = 3]
  pub rebuild_radius: usize,
  /// Largest number of leaves of a subtree that a refinement round builds again; larger subtrees stay unchanged.
  #[default = 24]
  #[schemars(range(min = REBUILD_MAX_LEAVES_MIN))]
  pub rebuild_max_leaves: usize,
  /// Number of leaf orders that each local rebuild tries: the order of the leaves, then random orders. The rebuild
  /// keeps the subtree with the lowest parsimony score.
  #[default = 4]
  #[schemars(range(min = REBUILD_ORDERS_MIN))]
  pub rebuild_orders: usize,
}

impl NativeNjParams {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    check_min("top_hits_factor", self.top_hits_factor, TOP_HITS_FACTOR_MIN)?;
    check_max("top_hits_factor", self.top_hits_factor, TOP_HITS_FACTOR_MAX)?;
    check_refine(self.rebuild_max_leaves, self.rebuild_orders)
  }

  pub(crate) fn build_params(&self, n_samples: usize, seed: u64) -> BuildParams {
    let top_hits = f64_to_usize_saturating((self.top_hits_factor * n_samples.to_f64_exact().sqrt()).round()).max(1);
    BuildParams {
      start: Start::NeighborJoining { top_hits },
      refine: refine_params(
        self.spr_rounds,
        self.fitch_refresh,
        RebuildParams {
          radius: self.rebuild_radius,
          max_leaves: self.rebuild_max_leaves,
          orders: self.rebuild_orders,
          seed,
        },
      ),
    }
  }
}

/// Named set of parameter values of a native method.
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
pub enum NativePreset {
  /// The settings of the builder benchmark.
  #[default]
  Default,
}

/// Order in which the samples join the tree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum PlacementOrder {
  /// A random order, drawn from the seed of the run.
  #[default]
  Random,
  /// The order of the alignment.
  Input,
  /// Samples with fewer missing sites first; ties keep the order of the alignment.
  FewestMissingFirst,
}

fn refine_params(spr_rounds: usize, fitch_refresh: bool, rebuild: RebuildParams) -> RefineParams {
  RefineParams {
    spr_rounds,
    fitch_refresh,
    rebuild: (rebuild.radius > 0).then_some(rebuild),
    scoring: ParsimonyScoring::Uniform,
    hypervariable_partition: false,
    reroot_before_refine: false,
    refresh_mode: RefreshMode::Fitch,
  }
}

fn check_refine(rebuild_max_leaves: usize, rebuild_orders: usize) -> Result<(), InvalidBuildParam> {
  check_min("rebuild_max_leaves", rebuild_max_leaves, REBUILD_MAX_LEAVES_MIN)?;
  check_min("rebuild_orders", rebuild_orders, REBUILD_ORDERS_MIN)
}

pub(crate) fn check_min<T: PartialOrd + fmt::Display + Copy>(
  field: &'static str,
  value: T,
  min: T,
) -> Result<(), InvalidBuildParam> {
  if matches!(value.partial_cmp(&min), Some(Ordering::Greater | Ordering::Equal)) {
    Ok(())
  } else {
    Err(InvalidBuildParam {
      field,
      value: value.to_string(),
      bound: format!("at least {min}"),
    })
  }
}

pub(crate) fn check_max<T: PartialOrd + fmt::Display + Copy>(
  field: &'static str,
  value: T,
  max: T,
) -> Result<(), InvalidBuildParam> {
  if matches!(value.partial_cmp(&max), Some(Ordering::Less | Ordering::Equal)) {
    Ok(())
  } else {
    Err(InvalidBuildParam {
      field,
      value: value.to_string(),
      bound: format!("at most {max}"),
    })
  }
}

pub(crate) fn check_above<T: PartialOrd + fmt::Display + Copy>(
  field: &'static str,
  value: T,
  min: T,
) -> Result<(), InvalidBuildParam> {
  if matches!(value.partial_cmp(&min), Some(Ordering::Greater)) {
    Ok(())
  } else {
    Err(InvalidBuildParam {
      field,
      value: value.to_string(),
      bound: format!("greater than {min}"),
    })
  }
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{field} is {value}, but must be {bound}")]
pub struct InvalidBuildParam {
  pub field: &'static str,
  pub value: String,
  pub bound: String,
}
