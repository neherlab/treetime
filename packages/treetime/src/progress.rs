use crate::timetree::convergence::metrics::IterationRecord;
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use strum_macros::Display;

pub trait StageSink: Send + Sync {
  fn report(&self, stage: &str, fraction: f64, message: &str);
  fn iteration(&self, _record: &IterationRecord) {}
}

pub trait LogSink: Send + Sync {
  fn log(&self, level: LogLevel, message: &str);
  fn log_enabled(&self, level: LogLevel) -> bool;
  fn warning(&self, warning: &RunWarning) {
    if self.log_enabled(LogLevel::Warn) {
      self.log(LogLevel::Warn, &warning.message);
    }
  }
}

pub struct NoopProgress;

impl StageSink for NoopProgress {
  fn report(&self, _stage: &str, _fraction: f64, _message: &str) {}
}

impl LogSink for NoopProgress {
  fn log(&self, _level: LogLevel, _message: &str) {}
  fn log_enabled(&self, _level: LogLevel) -> bool {
    false
  }
}

#[derive(Debug, Clone, JsonSchema, Serialize, Deserialize)]
pub struct LogEvent {
  pub level: LogLevel,
  pub message: String,
}

/// A problem that the run found and continued past, which makes its results less reliable.
#[derive(Debug, Clone, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct RunWarning {
  /// Kind of the problem.
  pub kind: RunWarningKind,
  /// The problem, as a sentence; the run log shows the same text.
  pub message: String,
  /// Every name the problem concerns, sorted; an edge is named by its child node. The message may show only some of them.
  pub names: Vec<String>,
}

/// Kind of a run warning.
#[derive(Debug, Clone, Copy, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RunWarningKind {
  /// More than one node of the input tree has the same name.
  DuplicateNodeNames,
  /// More than one sequence of an alignment has the same name.
  DuplicateSequenceNames,
  /// More than one row of the metadata table has the same name.
  DuplicateMetadataNames,
  /// Some cells of the date column hold an invalid date, such as `2021-02-29`; the run gives these samples no date (`--allow-invalid-dates`).
  InvalidDates,
  /// Every site of some CDSs of the annotation is also covered by a longer CDS, which owns the site, so the partition rules make no partition for these CDSs.
  CdsWithoutPartitionSites,
  /// The annotation reader left out CDSs that failed a check; the other CDSs read, and no partition or translation uses the left-out CDSs.
  AnnotationCdsRejected,
  /// In a sequence without CDS rows, the annotation reader made no CDS from some genes, because they failed a check; their sites read as non-coding.
  AnnotationGeneNotConverted,
  /// The annotation reader left out peptides that failed a check; no partition uses them.
  AnnotationPeptideRejected,
  /// No site of some partitions varies among the tips (one state fits every tip at each site), so the relative rate that the run estimates for such a partition runs to the lower end of its range.
  PartitionWithoutVariableSites,
  /// The branch-length optimizer did not converge on some edges: it reached its iteration limit, or it stopped at the upper end of its search interval while the likelihood still increased; their lengths may not maximize the likelihood.
  BranchLengthsNotConverged,
  /// The clock fit counted missing branch lengths as zero.
  MissingBranchLengths,
  /// Some final dates lie outside the input dates: a tip outside its own input date range, a tip without an input date outside the sampling period (the range from the earliest to the latest input date), or an internal node after the latest input date. The clock alone dates these nodes, as it does for the tips that the clock filter flagged.
  DatesOutsideInputDates,
  /// The run removed the tips that the clock filter flagged from the tree (`--prune-filtered-tips`); the outputs leave them out.
  FilteredTipsRemoved,
  /// The run removed the tips without a usable date from the tree (`--prune-undated-tips`); the outputs leave them out.
  UndatedTipsRemoved,
  /// The coordinates file of a mugration run has no coordinates for some values of the trait; the map of the Auspice tree leaves these locations out.
  LocationsWithoutCoordinates,
}

#[derive(Debug, Clone, Copy, Display, PartialEq, Eq, PartialOrd, Ord, JsonSchema, Serialize, Deserialize)]
#[strum(serialize_all = "UPPERCASE")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum LogLevel {
  Trace,
  Debug,
  Info,
  Warn,
  Error,
}

#[macro_export]
macro_rules! progress_log {
  ($sink:expr, $level:expr, $($arg:tt)*) => {
    if $sink.log_enabled($level) {
      $sink.log($level, &format!($($arg)*));
    }
  };
}

#[macro_export]
macro_rules! progress_error {
  ($sink:expr, $($arg:tt)*) => {
    $crate::progress_log!($sink, $crate::progress::LogLevel::Error, $($arg)*)
  };
}

#[macro_export]
macro_rules! progress_warn {
  ($sink:expr, $($arg:tt)*) => {
    $crate::progress_log!($sink, $crate::progress::LogLevel::Warn, $($arg)*)
  };
}

#[macro_export]
macro_rules! progress_info {
  ($sink:expr, $($arg:tt)*) => {
    $crate::progress_log!($sink, $crate::progress::LogLevel::Info, $($arg)*)
  };
}

#[macro_export]
macro_rules! progress_debug {
  ($sink:expr, $($arg:tt)*) => {
    $crate::progress_log!($sink, $crate::progress::LogLevel::Debug, $($arg)*)
  };
}

#[macro_export]
macro_rules! progress_trace {
  ($sink:expr, $($arg:tt)*) => {
    $crate::progress_log!($sink, $crate::progress::LogLevel::Trace, $($arg)*)
  };
}
