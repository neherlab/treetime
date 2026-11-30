use deser::Serialize;
use treetime_primitives::LogLh;

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct OptimizeTraceRow {
  pub log_lh: LogLh,
  pub log_lh_seq: LogLh,
  pub log_lh_indel: LogLh,
  pub indel_rate: f64,
}
