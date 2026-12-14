use crate::build::library_params::cmaple::{CmapleArgs, CmapleParams, CmaplePreset};
use crate::build::library_params::fasttree::{FasttreeArgs, FasttreeParams, FasttreePreset};
use crate::build::library_params::iqtree::{IqtreeArgs, IqtreeParams, IqtreePreset};
use crate::build::library_params::raxml_ng::{RaxmlNgArgs, RaxmlNgParams, RaxmlNgPreset};
use crate::build::library_params::raxml8::{Raxml8Args, Raxml8Params, Raxml8Preset};
use crate::build::library_params::veryfasttree::{VeryfasttreeArgs, VeryfasttreeParams, VeryfasttreePreset};
use crate::build::params::{
  InvalidBuildParam, NativeNjArgs, NativeNjParams, NativeParsimonyArgs, NativeParsimonyParams, NativePreset,
};
use crate::build::resolve::{Resolved, resolve_params};
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use strum::VariantNames;
use strum_macros::Display;
use treetime_phylo_sys::Library;

pub const BUILD_METHODS: [BuildMethod; 8] = [
  BuildMethod::NativeParsimony,
  BuildMethod::NativeNj,
  BuildMethod::Cmaple,
  BuildMethod::Iqtree,
  BuildMethod::Fasttree,
  BuildMethod::RaxmlNg,
  BuildMethod::Raxml8,
  BuildMethod::Veryfasttree,
];

pub fn available_methods() -> Vec<BuildMethod> {
  BUILD_METHODS
    .into_iter()
    .filter(|method| method.capability().available)
    .collect()
}

/// Method that builds the tree from the alignment.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum TreeBuildMethod {
  /// Places the samples one by one at their most parsimonious position, then refines the tree by subtree pruning and
  /// regrafting, in TreeTime itself.
  NativeParsimony,
  /// Builds a starting tree by neighbor joining on Jukes-Cantor distances, then refines it as `native-parsimony` does,
  /// in TreeTime itself.
  NativeNj,
  /// Maximum-likelihood tree search of CMAPLE, for alignments of closely related sequences.
  Cmaple,
  /// Maximum-likelihood tree search of IQ-TREE.
  Iqtree,
  /// Approximately maximum-likelihood tree search of FastTree.
  Fasttree,
  /// Maximum-likelihood tree search of RAxML-NG.
  RaxmlNg,
  /// Maximum-likelihood tree search of RAxML 8 (used by `augur tree --method raxml` and TreeTime 0.x).
  Raxml8,
  /// Approximately maximum-likelihood tree search of VeryFastTree, a parallel reimplementation of FastTree.
  Veryfasttree,
}

impl TreeBuildMethod {
  pub const fn method(self) -> BuildMethod {
    match self {
      Self::NativeParsimony => BuildMethod::NativeParsimony,
      Self::NativeNj => BuildMethod::NativeNj,
      Self::Cmaple => BuildMethod::Cmaple,
      Self::Iqtree => BuildMethod::Iqtree,
      Self::Fasttree => BuildMethod::Fasttree,
      Self::RaxmlNg => BuildMethod::RaxmlNg,
      Self::Raxml8 => BuildMethod::Raxml8,
      Self::Veryfasttree => BuildMethod::Veryfasttree,
    }
  }
}

/// Method that built a tree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Display, JsonSchema, Serialize, Deserialize)]
#[strum(serialize_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum BuildMethod {
  /// Parsimony placement and refinement in TreeTime.
  NativeParsimony,
  /// Neighbor joining and parsimony refinement in TreeTime.
  NativeNj,
  /// CMAPLE.
  Cmaple,
  /// IQ-TREE.
  Iqtree,
  /// FastTree.
  Fasttree,
  /// RAxML-NG.
  RaxmlNg,
  /// RAxML 8.
  Raxml8,
  /// VeryFastTree.
  Veryfasttree,
}

impl BuildMethod {
  pub const fn is_native(self) -> bool {
    matches!(self, Self::NativeParsimony | Self::NativeNj)
  }

  pub const fn capability(self) -> Capability {
    match self {
      Self::NativeParsimony => Capability {
        available: true,
        presets: NativePreset::VARIANTS,
      },
      Self::NativeNj => Capability {
        available: true,
        presets: NativePreset::VARIANTS,
      },
      Self::Cmaple => Capability {
        available: Library::Cmaple.is_available(),
        presets: CmaplePreset::VARIANTS,
      },
      Self::Iqtree => Capability {
        available: Library::Iqtree.is_available(),
        presets: IqtreePreset::VARIANTS,
      },
      Self::Fasttree => Capability {
        available: Library::Fasttree.is_available(),
        presets: FasttreePreset::VARIANTS,
      },
      Self::RaxmlNg => Capability {
        available: Library::RaxmlNg.is_available(),
        presets: RaxmlNgPreset::VARIANTS,
      },
      Self::Raxml8 => Capability {
        available: Library::Raxml8.is_available(),
        presets: Raxml8Preset::VARIANTS,
      },
      Self::Veryfasttree => Capability {
        available: Library::Veryfasttree.is_available(),
        presets: VeryfasttreePreset::VARIANTS,
      },
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Capability {
  pub available: bool,
  pub presets: &'static [&'static str],
}

#[derive(Clone, Debug, PartialEq)]
pub enum MethodArgs {
  NativeParsimony(NativeParsimonyArgs),
  NativeNj(NativeNjArgs),
  Cmaple(CmapleArgs),
  Iqtree(IqtreeArgs),
  Fasttree(FasttreeArgs),
  RaxmlNg(Box<RaxmlNgArgs>),
  Raxml8(Box<Raxml8Args>),
  Veryfasttree(Box<VeryfasttreeArgs>),
}

impl MethodArgs {
  pub fn defaults(method: BuildMethod) -> Self {
    match method {
      BuildMethod::NativeParsimony => Self::NativeParsimony(NativeParsimonyArgs::default()),
      BuildMethod::NativeNj => Self::NativeNj(NativeNjArgs::default()),
      BuildMethod::Cmaple => Self::Cmaple(CmapleArgs::default()),
      BuildMethod::Iqtree => Self::Iqtree(IqtreeArgs::default()),
      BuildMethod::Fasttree => Self::Fasttree(FasttreeArgs::default()),
      BuildMethod::RaxmlNg => Self::RaxmlNg(Box::default()),
      BuildMethod::Raxml8 => Self::Raxml8(Box::default()),
      BuildMethod::Veryfasttree => Self::Veryfasttree(Box::default()),
    }
  }

  pub const fn method(&self) -> BuildMethod {
    match self {
      Self::NativeParsimony(_) => BuildMethod::NativeParsimony,
      Self::NativeNj(_) => BuildMethod::NativeNj,
      Self::Cmaple(_) => BuildMethod::Cmaple,
      Self::Iqtree(_) => BuildMethod::Iqtree,
      Self::Fasttree(_) => BuildMethod::Fasttree,
      Self::RaxmlNg(_) => BuildMethod::RaxmlNg,
      Self::Raxml8(_) => BuildMethod::Raxml8,
      Self::Veryfasttree(_) => BuildMethod::Veryfasttree,
    }
  }

  pub fn resolve(&self) -> Result<ResolvedMethod, InvalidBuildParam> {
    let (preset, params) = match self {
      Self::NativeParsimony(args) => {
        let Resolved { preset, params } = resolve_params(args);
        params.validate()?;
        (preset.to_string(), MethodParams::NativeParsimony { parameters: params })
      },
      Self::NativeNj(args) => {
        let Resolved { preset, params } = resolve_params(args);
        params.validate()?;
        (preset.to_string(), MethodParams::NativeNj { parameters: params })
      },
      Self::Cmaple(args) => {
        let Resolved { preset, params } = resolve_params(args);
        (preset.to_string(), MethodParams::Cmaple { parameters: params })
      },
      Self::Iqtree(args) => {
        let Resolved { preset, params } = resolve_params(args);
        params.validate()?;
        (preset.to_string(), MethodParams::Iqtree { parameters: params })
      },
      Self::Fasttree(args) => {
        let Resolved { preset, params } = resolve_params(args);
        params.validate()?;
        (preset.to_string(), MethodParams::Fasttree { parameters: params })
      },
      Self::RaxmlNg(args) => {
        let Resolved { preset, params } = resolve_params(args.as_ref());
        params.validate()?;
        (preset.to_string(), MethodParams::RaxmlNg { parameters: params })
      },
      Self::Raxml8(args) => {
        let Resolved { preset, params } = resolve_params(args.as_ref());
        params.validate()?;
        (preset.to_string(), MethodParams::Raxml8 { parameters: params })
      },
      Self::Veryfasttree(args) => {
        let Resolved { preset, params } = resolve_params(args.as_ref());
        params.validate()?;
        (preset.to_string(), MethodParams::Veryfasttree { parameters: params })
      },
    };
    Ok(ResolvedMethod { preset, params })
  }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ResolvedMethod {
  pub preset: String,
  pub params: MethodParams,
}

/// Method that built a tree, with its complete parameters.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "method", rename_all = "kebab-case")]
#[deser(tag = "method", rename_all = "kebab-case")]
pub enum MethodParams {
  /// Parameters of `native-parsimony`.
  NativeParsimony { parameters: NativeParsimonyParams },
  /// Parameters of `native-nj`.
  NativeNj { parameters: NativeNjParams },
  /// Parameters of `cmaple`.
  Cmaple { parameters: CmapleParams },
  /// Parameters of `iqtree`.
  Iqtree { parameters: IqtreeParams },
  /// Parameters of `fasttree`.
  Fasttree { parameters: FasttreeParams },
  /// Parameters of `raxml-ng`.
  RaxmlNg { parameters: RaxmlNgParams },
  /// Parameters of `raxml8`.
  Raxml8 { parameters: Raxml8Params },
  /// Parameters of `veryfasttree`.
  Veryfasttree { parameters: VeryfasttreeParams },
}

impl MethodParams {
  pub const fn method(&self) -> BuildMethod {
    match self {
      Self::NativeParsimony { .. } => BuildMethod::NativeParsimony,
      Self::NativeNj { .. } => BuildMethod::NativeNj,
      Self::Cmaple { .. } => BuildMethod::Cmaple,
      Self::Iqtree { .. } => BuildMethod::Iqtree,
      Self::Fasttree { .. } => BuildMethod::Fasttree,
      Self::RaxmlNg { .. } => BuildMethod::RaxmlNg,
      Self::Raxml8 { .. } => BuildMethod::Raxml8,
      Self::Veryfasttree { .. } => BuildMethod::Veryfasttree,
    }
  }
}
