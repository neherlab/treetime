use crate::table_output::table_create;
use eyre::Report;
use std::path::Path;
use treetime::optimize::trace::OptimizeTraceRow;

pub fn write_optimize_trace_file(path: &Path, rows: &[OptimizeTraceRow]) -> Result<(), Report> {
  let mut writer = table_create(path)?;
  for row in rows {
    writer.write_row(row)?;
  }
  writer.finish()
}
