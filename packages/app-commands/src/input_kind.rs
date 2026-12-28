use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use strum_macros::Display;
use treetime_io::csv::DELIMITED_EXTENSIONS;
use treetime_io::fasta::FASTA_EXTENSIONS;
use treetime_io::tree::TREE_EXTENSIONS;
use treetime_utils::io::compression::COMPRESSION_EXTENSIONS;

const ANNOTATION_EXTENSIONS: [&str; 2] = ["gff3", "gff"];

/// Kind of input file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Display, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[strum(serialize_all = "kebab-case")]
pub enum InputKind {
  Tree,
  Metadata,
  Alignment,
  Annotation,
}

impl InputKind {
  pub const fn setting(self) -> &'static str {
    match self {
      Self::Tree => "tree",
      Self::Metadata => "metadata",
      Self::Alignment | Self::Annotation => "alignment",
    }
  }

  pub const fn label(self) -> &'static str {
    match self {
      Self::Tree => "Tree",
      Self::Metadata => "Metadata",
      Self::Alignment => "Alignment",
      Self::Annotation => "Annotation",
    }
  }

  pub const fn formats(self) -> &'static str {
    match self {
      Self::Tree => "Newick or Nexus",
      Self::Metadata => "CSV, TSV or SSV table",
      Self::Alignment => "Aligned FASTA",
      Self::Annotation => "GFF3",
    }
  }

  pub fn extensions(self) -> Vec<String> {
    let formats: Vec<&str> = match self {
      Self::Tree => TREE_EXTENSIONS.to_vec(),
      Self::Metadata => DELIMITED_EXTENSIONS.iter().map(|(extension, _)| *extension).collect(),
      Self::Alignment => FASTA_EXTENSIONS.to_vec(),
      Self::Annotation => ANNOTATION_EXTENSIONS.to_vec(),
    };
    formats
      .into_iter()
      .chain(COMPRESSION_EXTENSIONS)
      .map(str::to_owned)
      .collect()
  }
}
