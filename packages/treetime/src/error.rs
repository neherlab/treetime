use crate::cancel::CancelledError;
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
pub enum OperationError {
  #[display("{_0}")]
  InvalidParams(Report),

  #[display("{_0}")]
  InvalidInput(Report),

  #[display("{_0}")]
  SourceFailed(Report),

  #[display("Operation cancelled")]
  Cancelled,

  #[display("{_0}")]
  InferenceFailed(Report),

  #[display("{_0}")]
  SinkFailed(Report),
}

impl OperationError {
  pub fn into_report(self) -> Report {
    match self {
      Self::Cancelled => Report::new(CancelledError),
      Self::InvalidParams(report)
      | Self::InvalidInput(report)
      | Self::SourceFailed(report)
      | Self::InferenceFailed(report)
      | Self::SinkFailed(report) => report,
    }
  }

  pub fn classify(report: Report) -> Self {
    if report.downcast_ref::<CancelledError>().is_some() {
      Self::Cancelled
    } else if report.downcast_ref::<InputError>().is_some() || report.downcast_ref::<NoPositiveRateRoot>().is_some() {
      Self::InvalidInput(report)
    } else {
      Self::InferenceFailed(report)
    }
  }

  fn report(&self) -> Option<&Report> {
    match self {
      Self::InvalidParams(report)
      | Self::InvalidInput(report)
      | Self::SourceFailed(report)
      | Self::InferenceFailed(report)
      | Self::SinkFailed(report) => Some(report),
      Self::Cancelled => None,
    }
  }
}

impl std::error::Error for OperationError {
  fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
    let error: &(dyn std::error::Error + 'static) = self.report()?.as_ref();
    error.source()
  }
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
