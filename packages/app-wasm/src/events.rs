use crate::json_float::JsonFloat;
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use strum_macros::IntoStaticStr;
use treetime::progress::{LogEvent, LogLevel, LogSink, RunWarning, StageSink};
use treetime::timetree::convergence::metrics::IterationRecord;
use treetime_schema::skip_serializing_optionals;

pub struct JobProgress<F: Fn(JobEvent) + Send + Sync> {
  emit: F,
}

impl<F: Fn(JobEvent) + Send + Sync> JobProgress<F> {
  pub const fn new(emit: F) -> Self {
    Self { emit }
  }
}

impl<F: Fn(JobEvent) + Send + Sync> StageSink for JobProgress<F> {
  fn report(&self, stage: &str, fraction: f64, message: &str) {
    (self.emit)(JobEvent::Progress {
      data: ProgressEvent {
        stage: stage.to_owned(),
        fraction,
        message: message.to_owned(),
      },
    });
  }

  fn iteration(&self, record: &IterationRecord) {
    (self.emit)(JobEvent::Iteration {
      data: IterationEvent::from(record),
    });
  }
}

impl<F: Fn(JobEvent) + Send + Sync> LogSink for JobProgress<F> {
  fn log(&self, level: LogLevel, message: &str) {
    (self.emit)(JobEvent::Log {
      data: LogEvent {
        level,
        message: message.to_owned(),
      },
    });
  }

  fn log_enabled(&self, _level: LogLevel) -> bool {
    true
  }

  fn warning(&self, warning: &RunWarning) {
    (self.emit)(JobEvent::Warning { data: warning.clone() });
  }
}

/// Event of a running command, in the order the command emits them.
#[derive(Clone, Debug, JsonSchema, IntoStaticStr, Serialize, Deserialize)]
#[schemars(tag = "type", rename_all = "kebab-case")]
#[deser(tag = "type", rename_all = "kebab-case")]
#[strum(serialize_all = "kebab-case")]
pub enum JobEvent {
  /// A stage of the computation began or advanced.
  Progress { data: ProgressEvent },
  /// A diagnostic message of the computation.
  Log { data: LogEvent },
  /// Convergence values of one timetree optimization iteration.
  Iteration { data: IterationEvent },
  /// A problem that the run found and continued past; the log shows no separate message for it.
  Warning { data: RunWarning },
}

#[derive(Debug, Clone, JsonSchema, Serialize, Deserialize)]
pub struct ProgressEvent {
  pub stage: String,
  pub fraction: f64,
  pub message: String,
}

/// Convergence values of one timetree optimization iteration, as the tracelog records them, with the clock model the
/// iteration used.
#[derive(Clone, Debug, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct IterationEvent {
  /// Iteration number, starting at 1.
  pub iteration: usize,
  /// Number of ancestral sequence states that changed in this iteration.
  pub n_diff: usize,
  /// Number of nodes added by polytomy resolution in this iteration.
  pub n_resolved: usize,
  /// Largest change of a node time, in years.
  pub max_time_change: Option<JsonFloat>,
  /// Root-mean-square change of the node times, in years.
  pub rms_time_change: Option<JsonFloat>,
  /// Number of nodes that gained or lost a date in this iteration.
  pub n_date_presence_changes: usize,
  /// Log likelihood of the sequences.
  pub log_lh_seq: Option<JsonFloat>,
  /// Log marginal likelihood of the node times: branch-time likelihoods relative to each branch's sequence optimum, coalescent prior included.
  pub log_lh_time: Option<JsonFloat>,
  /// Log likelihood of the coalescent prior.
  pub log_lh_coal: Option<JsonFloat>,
  /// Clock rate of the clock model the iteration used, in substitutions per site per year.
  pub clock_rate: JsonFloat,
  /// Squared correlation coefficient of the root-to-tip regression of that clock model; absent for a fixed rate.
  pub r_squared: Option<JsonFloat>,
}

impl From<&IterationRecord> for IterationEvent {
  fn from(record: &IterationRecord) -> Self {
    let metrics = &record.metrics;
    Self {
      iteration: record.iteration,
      n_diff: metrics.n_diff,
      n_resolved: metrics.n_resolved,
      max_time_change: metrics.max_time_change.map(JsonFloat),
      rms_time_change: metrics.rms_time_change.map(JsonFloat),
      n_date_presence_changes: metrics.n_date_presence_changes,
      log_lh_seq: metrics.log_lh_seq.map(JsonFloat::from),
      log_lh_time: metrics.log_lh_time.map(JsonFloat::from),
      log_lh_coal: metrics.log_lh_coal.map(JsonFloat::from),
      clock_rate: JsonFloat(record.clock.clock_rate),
      r_squared: record.clock.r_squared.map(JsonFloat),
    }
  }
}
