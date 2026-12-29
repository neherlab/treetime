use crate::optimize::indel::IndelPolicy;
use crate::optimize::partition_rates::PartitionRates;
use smart_default::SmartDefault;
use strum_macros::Display;

#[derive(Copy, Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Default)]
pub enum InitialGuessMode {
  #[default]
  Auto,
  Always,
  Never,
}

#[derive(Copy, Debug, Clone, PartialEq, Eq)]
pub enum ExistingBranchLengths {
  Keep,
  Overwrite,
}

#[derive(Clone, Copy, Debug, SmartDefault)]
pub struct OptimizeLoopSettings {
  #[default = 10]
  pub max_iter: usize,
  #[default = 0.1]
  pub dp: f64,
  pub damping: f64,
  pub opt_method: BranchOptMethod,
  pub indel_policy: IndelPolicy,
  pub topology_ops: TopologyOps,
  pub partition_rates: PartitionRates,
  /// SPR refinement of the topology before the final phase, sparse representation only; off when `None`.
  pub spr: Option<SprSettings>,
}

/// The SPR refinement: cycles of rounds of compatible SPR moves, each cycle followed by the branch-length and rate
/// optimisation of the loop, on the sequence likelihood alone. See `kb/proposals/spr-in-optimize.md`.
#[derive(Copy, Clone, Debug, PartialEq, SmartDefault)]
pub struct SprSettings {
  /// The least gain in log-likelihood over the tree a move needs.
  #[default = 1e-3]
  pub min_gain: f64,
  /// How many edges from a pruned subtree the search scores places.
  #[default = 10]
  pub radius: usize,
  /// The most cycles of rounds and branch-length optimisation.
  #[default = 10]
  pub max_cycles: usize,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq, SmartDefault)]
pub struct TopologyOps {
  #[default = true]
  pub collapse_short_branches: bool,
  #[default = true]
  pub merge_siblings: bool,
  #[default = true]
  pub flip_parent_child: bool,
}

impl TopologyOps {
  pub const NONE: Self = Self {
    collapse_short_branches: false,
    merge_siblings: false,
    flip_parent_child: false,
  };
}

#[derive(Copy, Clone, Debug, Display, PartialEq, Eq, SmartDefault)]
#[strum(serialize_all = "kebab-case")]
pub enum BranchOptMethod {
  #[default]
  Brent,
  Newton,
}
