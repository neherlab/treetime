use derive_more::Display;
use eyre::Report;
use treetime_phylo_sys::{BuildError, BuildErrorKind};

pub fn is_out_of_memory(report: &Report) -> bool {
  report.chain().any(|error| {
    error
      .downcast_ref::<BuildError>()
      .is_some_and(|error| error.kind == BuildErrorKind::OutOfMemory)
  })
}

pub(crate) fn input_error(message: impl Into<String>) -> Report {
  Report::new(InputError(message.into()))
}

#[derive(Debug, Display)]
#[display("{_0}")]
pub struct InputError(String);

impl std::error::Error for InputError {}

#[derive(Debug, Display)]
#[display(
  "Clock rate is negative for all root positions. The data may lack temporal signal. Please specify --clock-rate explicitly."
)]
pub(crate) struct NoPositiveRateRoot;

impl std::error::Error for NoPositiveRateRoot {}
