use crate::alphabet::alphabet::AlphabetName;
use crate::build::method::BuildMethod;
use derive_more::{Display, Error};
use itertools::Itertools;

pub const MIN_SEQUENCES: usize = 3;

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
pub enum TreeBuildError {
  #[display("Building a tree requires a nucleotide alignment, but the alignment uses the alphabet '{alphabet}'.")]
  NonNucleotideAlphabet { alphabet: AlphabetName },

  #[display("Building a tree requires at least {MIN_SEQUENCES} sequences, but the alignment has {count}.")]
  TooFewSequences { count: usize },

  #[display(
    "Building a tree requires a name for every sequence, but the sequences at these positions of the alignment have an empty name: {}.",
    numbers.iter().join(", ")
  )]
  EmptyNames { numbers: Vec<usize> },

  #[display(
    "Building a tree requires a distinct name for every sequence, but these names occur more than once in the alignment: {}.",
    names.iter().join(", ")
  )]
  DuplicateNames { names: Vec<String> },

  #[display(
    "The tree-building method {method} is not available in this build of TreeTime. The available methods are: {}.",
    available.iter().join(", ")
  )]
  Unavailable {
    method: BuildMethod,
    available: Vec<BuildMethod>,
  },
}
