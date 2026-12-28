use crate::build::error::TreeBuildError;
use derive_more::Display;
use eyre::Report;
use std::error::Error;
use treetime_phylo_sys::{BuildError, BuildErrorKind};
use treetime_utils::io::file::FileReadError;

pub fn is_input_error(report: &Report) -> bool {
  carries::<FileReadError>(report)
    || carries::<InputError>(report)
    || carries::<NoPositiveRateRoot>(report)
    || carries::<TreeBuildError>(report)
    || report.chain().any(|error| {
      error
        .downcast_ref::<BuildError>()
        .is_some_and(|error| error.kind == BuildErrorKind::InvalidInput)
    })
}

pub fn is_out_of_memory(report: &Report) -> bool {
  report.chain().any(|error| {
    error
      .downcast_ref::<BuildError>()
      .is_some_and(|error| error.kind == BuildErrorKind::OutOfMemory)
  })
}

fn carries<T: Error + Send + Sync + 'static>(report: &Report) -> bool {
  report.downcast_ref::<T>().is_some() || report.chain().any(|error| error.is::<T>())
}

pub(crate) fn input_error(message: impl Into<String>) -> Report {
  Report::new(InputError(message.into()))
}

#[derive(Debug, Display)]
#[display("{_0}")]
pub(crate) struct InputError(String);

impl Error for InputError {}

#[derive(Debug, Display)]
#[display(
  "Clock rate is negative for all root positions. The data may lack temporal signal. Please specify --clock-rate explicitly."
)]
pub(crate) struct NoPositiveRateRoot;

impl Error for NoPositiveRateRoot {}
