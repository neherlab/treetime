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
}

#[derive(Copy, Clone, Debug, PartialEq, SmartDefault)]
pub struct TopologyOps {
  #[default = true]
  pub collapse_short_branches: bool,
  #[default = true]
  pub merge_siblings: bool,
  #[default = true]
  pub flip_parent_child: bool,
  pub regraft: Option<RegraftSettings>,
}

impl TopologyOps {
  pub const NONE: Self = Self {
    collapse_short_branches: false,
    merge_siblings: false,
    flip_parent_child: false,
    regraft: None,
  };
}

#[derive(Copy, Clone, Debug, PartialEq, SmartDefault)]
pub struct RegraftSettings {
  #[default = 4]
  pub max_radius: usize,
  #[default = 10.0]
  pub drop: f64,
  #[default = 3]
  pub optimize: usize,
  #[default = 0.1]
  pub min_gain: f64,
  pub slack: Option<usize>,
}

#[derive(Copy, Clone, Debug, Display, PartialEq, Eq, SmartDefault)]
#[strum(serialize_all = "kebab-case")]
pub enum BranchOptMethod {
  #[default]
  Brent,
  Newton,
}
