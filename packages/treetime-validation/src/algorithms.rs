use clap::ValueEnum;
use eyre::Report;
use strum::IntoEnumIterator;
use strum_macros::{Display, EnumIter, EnumString};
pub use treetime_ops::traits::{ConvolveAlgo, MultiplyAlgo};
use treetime_ops::{
  AggressiveMultiply, DirectConvolve, FftConvolve, LogScaleMultiply, NdarrayConvolve, PointwiseMultiply,
};
use treetime_utils::make_error;

pub(crate) trait Selection: IntoEnumIterator + PartialEq + Clone {
  const ALL: Self;

  fn all() -> Vec<Self> {
    Self::iter().filter(|item| *item != Self::ALL).collect()
  }

  fn expand(items: &[Self]) -> Vec<Self> {
    if items.contains(&Self::ALL) {
      Self::all()
    } else {
      items.to_vec()
    }
  }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Display, EnumString, EnumIter, ValueEnum)]
#[strum(serialize_all = "kebab-case")]
#[clap(rename_all = "kebab-case")]
pub enum ConvolutionAlgorithm {
  All,
  Direct,
  NdarrayConv,
  Fft,
}

impl Selection for ConvolutionAlgorithm {
  const ALL: Self = Self::All;
}

impl ConvolutionAlgorithm {
  pub(crate) fn instantiate(self) -> Result<Box<dyn ConvolveAlgo>, Report> {
    match self {
      Self::All => make_error!("Cannot instantiate All meta-variant; use expand() first"),
      Self::Direct => Ok(Box::new(DirectConvolve)),
      Self::NdarrayConv => Ok(Box::new(NdarrayConvolve)),
      Self::Fft => Ok(Box::new(FftConvolve)),
    }
  }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Display, EnumString, EnumIter, ValueEnum)]
#[strum(serialize_all = "kebab-case")]
#[clap(rename_all = "kebab-case")]
pub enum MultiplicationAlgorithm {
  All,
  Pointwise,
  LogScale,
  Aggressive,
}

impl Selection for MultiplicationAlgorithm {
  const ALL: Self = Self::All;
}

impl MultiplicationAlgorithm {
  pub(crate) fn instantiate(self) -> Result<Box<dyn MultiplyAlgo>, Report> {
    match self {
      Self::All => make_error!("Cannot instantiate All meta-variant; use expand() first"),
      Self::Pointwise => Ok(Box::new(PointwiseMultiply)),
      Self::LogScale => Ok(Box::new(LogScaleMultiply)),
      Self::Aggressive => Ok(Box::new(AggressiveMultiply)),
    }
  }
}
