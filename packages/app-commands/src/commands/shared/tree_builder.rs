use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::mirror_enum::impl_from_mirror;
use crate::commands::shared::tree_input::TreeBuild;
#[cfg(feature = "clap")]
use crate::config::cli_value::parse_setting_value;
use crate::config::requirements::Requirement;
#[cfg(feature = "clap")]
use clap::ValueHint;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::Itertools;
use schemars::JsonSchema;
use std::path::PathBuf;
use treetime::build::library_params::cmaple::CmapleArgs;
use treetime::build::library_params::fasttree::FasttreeArgs;
use treetime::build::library_params::iqtree::IqtreeArgs;
use treetime::build::library_params::raxml_ng::RaxmlNgArgs;
use treetime::build::library_params::raxml8::Raxml8Args;
use treetime::build::library_params::veryfasttree::VeryfasttreeArgs;
use treetime::build::method::{BuildMethod, MethodArgs, TreeBuildMethod, available_methods};
use treetime::build::params::{NativeNjArgs, NativeParsimonyArgs};
use treetime_schema::{schema_defaults, skip_serializing_optionals};

pub const TREE_BUILDER_PARAMS_KEY: &str = "tree_builder_params";

pub const BUILD_TREE_KEY: &str = "build_tree";

pub const TREE_BUILDER_REQUIREMENTS: &[Requirement] = &[Requirement {
  setting: "tree_builder_params",
  requires: "tree_builder",
}];

pub const BUILD_TREE_REQUIREMENTS: &[Requirement] = &[
  Requirement {
    setting: "build_tree",
    requires: "alignment",
  },
  Requirement {
    setting: "tree_builder",
    requires: "build_tree",
  },
  Requirement {
    setting: "tree_builder_params",
    requires: "build_tree",
  },
];

pub const BUILD_TREE_SEED_REQUIREMENTS: &[Requirement] = &[Requirement {
  setting: "seed",
  requires: "build_tree",
}];

pub const MISSING_TREE_TIP: &str = "to build the tree from the alignment, add --build-tree";

pub const BUILD_TREE_RANDOM_STEP: &str = "the tree build";

/// Building the tree from the alignment, for the commands that otherwise read the tree with `--tree`.
#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct BuildTreeArgs {
  /// Build the tree from the alignment instead of reading it with `--tree`
  ///
  /// TreeTime builds the tree with the method of `--tree-builder` from the sequences of one alignment file given with
  /// `--alignment`, and keeps the root that the method returns and the branch lengths that the method estimates. The
  /// alignment is one partition: partition rules and model files with several partitions are errors. The seed of
  /// `--seed` also drives the build.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, help_heading = "Tree building"))]
  pub build_tree: bool,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub tree_builder: TreeBuilderArgs,

  /// Path to output the tree that `--build-tree` built, in Newick format
  ///
  /// TreeTime writes the tree as soon as the build ends, with the branch lengths of the method, before the command
  /// changes it. The file holds the tree that the command then reads as its input tree. Requires `--build-tree`.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, value_hint = ValueHint::FilePath, help_heading = "Tree building")
  )]
  #[schemars(extend("x-path" = "output"))]
  pub output_inferred_tree_nwk: Option<PathBuf>,
}

impl BuildTreeArgs {
  pub fn tree_build(self) -> Result<Option<TreeBuild>, Report> {
    let Self {
      build_tree,
      tree_builder,
      ..
    } = self;
    build_tree
      .then(|| {
        Ok(TreeBuild {
          method: tree_builder.method_args()?,
        })
      })
      .transpose()
  }
}

/// Method and parameters of the tree build.
#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct TreeBuilderArgs {
  /// Method that builds the tree from the alignment
  ///
  /// Every tree build requires a method.
  #[cfg_attr(
    feature = "clap",
    clap(long, value_enum, value_name = "METHOD", help_heading = "Tree building")
  )]
  pub tree_builder: Option<TreeBuilderCli>,

  /// Parameters of the tree-building method, as a JSON or YAML map
  ///
  /// The map holds one entry for the method of `--tree-builder`, named after the method, with an optional `preset` and
  /// the fields of the method, for example `--tree-builder iqtree --tree-builder-params '{"iqtree": {"preset":
  /// "thorough", "initial_trees": 20}}'`. Each field left out takes its value from the preset, and the preset left out
  /// is the default preset of the method. An entry for another method than the one of `--tree-builder` is an error. The
  /// value of the command line replaces the whole `tree_builder_params` map of a config file. Requires
  /// `--tree-builder`.
  #[cfg_attr(
    feature = "clap",
    clap(
      long,
      value_name = "MAP",
      value_parser = parse_tree_builder_params,
      hide_short_help = true,
      help_heading = "Tree building"
    )
  )]
  pub tree_builder_params: Option<TreeBuilderParams>,
}

impl TreeBuilderArgs {
  pub fn method_args(self) -> Result<MethodArgs, Report> {
    let Self {
      tree_builder,
      tree_builder_params,
    } = self;
    let Some(method) = tree_builder.map(|method| TreeBuildMethod::from(method).method()) else {
      return Err(argument_error(
        &["tree_builder"],
        format!(
          "building a tree requires a method: add --tree-builder <method> with one of the methods of this build of \
           TreeTime: {}",
          available_methods().iter().join(", ")
        ),
      ));
    };
    let params = tree_builder_params.unwrap_or_default();
    if let Some(other) = params.given_methods().into_iter().find(|other| *other != method) {
      return Err(argument_error(
        &[TREE_BUILDER_PARAMS_KEY, "tree_builder"],
        format!(
          "{TREE_BUILDER_PARAMS_KEY}.{other} sets parameters of the method {other}, but --tree-builder is {method}: \
           remove the entry {other}, or build with --tree-builder {other}"
        ),
      ));
    }
    let args = params.into_method_args(method);
    args.resolve().map_err(|invalid| {
      argument_error(
        &[TREE_BUILDER_PARAMS_KEY],
        format!(
          "{TREE_BUILDER_PARAMS_KEY}.{method}.{} is {}, but must be {}",
          invalid.field, invalid.value, invalid.bound
        ),
      )
    })?;
    Ok(args)
  }
}

#[cfg(feature = "clap")]
pub fn parse_tree_builder_params(text: &str) -> Result<TreeBuilderParams, String> {
  parse_setting_value(TREE_BUILDER_PARAMS_KEY, text)
}

/// Parameters of the tree-building methods: at most one entry, for the method of `tree_builder`, named after the
/// method. Each entry holds an optional preset and the fields of its method; each field left out takes its value from
/// the preset.
#[derive(Debug, Clone, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(deny_unknown_fields, rename_all = "kebab-case")]
#[deser(default, deny_unknown_fields, rename_all = "kebab-case")]
pub struct TreeBuilderParams {
  /// Parameters of `native-parsimony`.
  pub native_parsimony: Option<NativeParsimonyArgs>,
  /// Parameters of `native-nj`.
  pub native_nj: Option<NativeNjArgs>,
  /// Parameters of `cmaple`.
  pub cmaple: Option<CmapleArgs>,
  /// Parameters of `iqtree`.
  pub iqtree: Option<IqtreeArgs>,
  /// Parameters of `fasttree`.
  pub fasttree: Option<FasttreeArgs>,
  /// Parameters of `raxml-ng`.
  pub raxml_ng: Option<RaxmlNgArgs>,
  /// Parameters of `raxml8`.
  pub raxml8: Option<Raxml8Args>,
  /// Parameters of `veryfasttree`.
  pub veryfasttree: Option<VeryfasttreeArgs>,
}

impl TreeBuilderParams {
  pub fn given_methods(&self) -> Vec<BuildMethod> {
    let Self {
      native_parsimony,
      native_nj,
      cmaple,
      iqtree,
      fasttree,
      raxml_ng,
      raxml8,
      veryfasttree,
    } = self;
    [
      (BuildMethod::NativeParsimony, native_parsimony.is_some()),
      (BuildMethod::NativeNj, native_nj.is_some()),
      (BuildMethod::Cmaple, cmaple.is_some()),
      (BuildMethod::Iqtree, iqtree.is_some()),
      (BuildMethod::Fasttree, fasttree.is_some()),
      (BuildMethod::RaxmlNg, raxml_ng.is_some()),
      (BuildMethod::Raxml8, raxml8.is_some()),
      (BuildMethod::Veryfasttree, veryfasttree.is_some()),
    ]
    .into_iter()
    .filter_map(|(method, given)| given.then_some(method))
    .collect_vec()
  }

  fn into_method_args(self, method: BuildMethod) -> MethodArgs {
    match method {
      BuildMethod::NativeParsimony => MethodArgs::NativeParsimony(self.native_parsimony.unwrap_or_default()),
      BuildMethod::NativeNj => MethodArgs::NativeNj(self.native_nj.unwrap_or_default()),
      BuildMethod::Cmaple => MethodArgs::Cmaple(self.cmaple.unwrap_or_default()),
      BuildMethod::Iqtree => MethodArgs::Iqtree(self.iqtree.unwrap_or_default()),
      BuildMethod::Fasttree => MethodArgs::Fasttree(self.fasttree.unwrap_or_default()),
      BuildMethod::RaxmlNg => MethodArgs::RaxmlNg(Box::new(self.raxml_ng.unwrap_or_default())),
      BuildMethod::Raxml8 => MethodArgs::Raxml8(Box::new(self.raxml8.unwrap_or_default())),
      BuildMethod::Veryfasttree => MethodArgs::Veryfasttree(Box::new(self.veryfasttree.unwrap_or_default())),
    }
  }
}

/// Method that builds the tree from the alignment.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, JsonSchema, Serialize, Deserialize)]
#[cfg_attr(feature = "clap", derive(clap::ValueEnum))]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[schemars(rename = "TreeBuildMethod")]
pub enum TreeBuilderCli {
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

impl_from_mirror!(TreeBuilderCli => TreeBuildMethod { NativeParsimony, NativeNj, Cmaple, Iqtree, Fasttree, RaxmlNg, Raxml8, Veryfasttree });
