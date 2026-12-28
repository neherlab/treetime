use app_commands::config::source::{ConfigProblem, InvalidConfig};
use derive_more::Display;
use deser::Serialize;
use eyre::Report;
use schemars::JsonSchema;
use std::any::Any;
use std::error::Error;
use treetime::error::InputError;
use treetime_schema::skip_serializing_optionals;
use treetime_utils::error::{ReportChain, panic_message};

/// Error of an operation of the web module.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct ErrorResponse {
  /// Class of the error.
  pub code: ErrorCode,
  /// What failed.
  pub message: String,
  /// Underlying causes, outermost first.
  pub causes: Vec<String>,
  /// Problems of the configuration, each at its place in the configuration text, for an invalid configuration.
  pub problems: Option<Vec<ConfigProblem>>,
}

impl ErrorResponse {
  pub fn from_report(report: &Report, fallback: ErrorCode) -> Self {
    let ReportChain { message, causes } = ReportChain::of(report);
    let problems = InvalidConfig::problems_of(report);
    Self {
      code: ErrorCode::of(report, fallback),
      message,
      causes,
      problems: (!problems.is_empty()).then_some(problems),
    }
  }

  pub fn from_panic(payload: &(dyn Any + Send)) -> Self {
    Self {
      code: ErrorCode::Internal,
      message: "the operation stopped after an internal error".to_owned(),
      causes: panic_message(payload).into_iter().collect(),
      problems: None,
    }
  }
}

/// Class of an error of the web module.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum ErrorCode {
  /// The configuration is invalid.
  InvalidConfig,
  /// An input file cannot be read or holds invalid data.
  InvalidInput,
  /// The command failed while it ran.
  Execution,
  /// The module failed.
  Internal,
}

impl ErrorCode {
  pub fn of(report: &Report, fallback: Self) -> Self {
    if report.downcast_ref::<InvalidConfig>().is_some() {
      Self::InvalidConfig
    } else if report.downcast_ref::<InputError>().is_some() || report.downcast_ref::<MissingInput>().is_some() {
      Self::InvalidInput
    } else {
      fallback
    }
  }
}

#[derive(Debug, Display)]
#[display("the input file '{path}' of the setting `{setting}` is not among the input files of the run")]
pub struct MissingInput {
  pub setting: String,
  pub path: String,
}

impl Error for MissingInput {}
