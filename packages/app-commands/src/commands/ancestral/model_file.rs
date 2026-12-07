use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::documented_default::documented_default;
use crate::commands::shared::mirror_enum::impl_from_mirror;
#[cfg(feature = "clap")]
use clap::ValueHint;
use deser::{Deserialize, Serialize};
use eyre::Report;
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use treetime::alphabet::alphabet::{Alphabet, AlphabetName};
use treetime::gtr::get_gtr::{BranchLengthUnit, ModelOutput};
use treetime::gtr::model_document::{DocumentModels, read_model_document};
use treetime_graph::key_map::EdgeMap;
use treetime_schema::{schema_defaults, skip_serializing_optionals};
use treetime_utils::error::report_to_string;
use treetime_utils::io::json::json_read_file;

pub const BRANCH_LENGTH_UNIT_DEFAULT: BranchLengthUnitCli = BranchLengthUnitCli::SubstitutionsPerSite;

pub fn read_model_file(path: &Path, alphabet: Option<AlphabetName>) -> Result<Arc<DocumentModels>, Report> {
  let alphabet = Alphabet::new(alphabet.unwrap_or_default())?;
  let document: ModelOutput = json_read_file(path).map_err(|report| model_file_error(path, &report))?;
  let models = read_model_document(document, &alphabet).map_err(|report| model_file_error(path, &report))?;
  Ok(Arc::new(models))
}

pub fn reconstruction_branch_lengths(
  document: Option<&DocumentModels>,
  tree_unit: BranchLengthUnit,
  lengths: &EdgeMap<Option<f64>>,
) -> Result<EdgeMap<Option<f64>>, Report> {
  match document {
    Some(document) => document
      .tree_branch_lengths(tree_unit, lengths)
      .map_err(|report| argument_error(&["model_file", "branch_length_unit"], report_to_string(&report))),
    None => Ok(lengths.clone()),
  }
}

pub fn resolve_branch_length_unit(branch_length_unit: Option<BranchLengthUnitCli>) -> BranchLengthUnit {
  branch_length_unit.unwrap_or(BRANCH_LENGTH_UNIT_DEFAULT).into()
}

/// Substitution models of an earlier run, and the unit of the branch lengths of the input tree
#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
#[cfg_attr(
  feature = "clap",
  command(mut_arg("branch_length_unit", |arg| documented_default(&BRANCH_LENGTH_UNIT_DEFAULT).help(arg)))
)]
pub struct ModelFileArgs {
  /// Model document of an earlier run (`--output-model`), whose partitions and substitution models the reconstruction
  /// uses
  ///
  /// The document defines the partitions (the site ranges of each `--alignment` item, which then takes no `partitions`)
  /// and the substitution model of each partition (`W`, `pi`, the rate `mu` and the gamma rate categories), and names
  /// the unit of branch length in which the rates apply. The reconstruction uses these models as they are and estimates
  /// no parameter. The run needs the alignment files of the run that wrote the document, in the same order and with the
  /// same numbers of sites. A model document of `timetree` also converts its time tree: give that tree with
  /// `--branch-length-unit years`. With `--output-model`, the run writes the models as it read them, with the unit and
  /// the clock of the document. A path that ends in `.gz`, `.bz2`, `.xz`, or `.zst` reads a compressed file.
  #[cfg_attr(
    feature = "clap",
    clap(
      long,
      hide_short_help = true,
      value_hint = ValueHint::FilePath,
      conflicts_with_all = ["model", "model_params", "gamma_categories", "shared_params"],
      help_heading = "Substitution model"
    )
  )]
  #[schemars(extend("x-path" = "input"))]
  pub model_file: Option<PathBuf>,

  /// Unit of the branch lengths of the input tree
  ///
  /// `substitutions-per-site`: expected substitutions per site, as in the trees of `optimize` and `ancestral` and the
  /// divergence tree of `timetree` (`--output-divergence-tree-nwk`). `years`: years, as in the time tree of `timetree`.
  /// With `--model-file` and a tree in years, the clock rate of a model document of `timetree` converts each branch
  /// length into substitutions per site (a negative length counts as 0); a document of a run with a relaxed clock
  /// (`--relax`) cannot convert it. Without `--model-file`, `ancestral` estimates the rates in the unit of its tree, and
  /// the setting names that unit in the document of `--output-model`. The output trees keep the branch lengths of the
  /// input tree.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, value_enum, help_heading = "Input data")
  )]
  #[schemars(transform = documented_default(&BRANCH_LENGTH_UNIT_DEFAULT))]
  pub branch_length_unit: Option<BranchLengthUnitCli>,
}

#[derive(Copy, Debug, Clone, PartialEq, Eq, PartialOrd, Ord, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[cfg_attr(feature = "clap", derive(clap::ValueEnum))]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[schemars(rename = "BranchLengthUnit")]
pub enum BranchLengthUnitCli {
  /// Expected substitutions per site.
  #[default]
  SubstitutionsPerSite,
  /// Years.
  Years,
}

impl_from_mirror!(BranchLengthUnitCli => BranchLengthUnit { SubstitutionsPerSite, Years });

fn model_file_error(path: &Path, report: &Report) -> Report {
  argument_error(
    &["model_file"],
    format!("--model-file '{}': {}", path.display(), report_to_string(report)),
  )
}
