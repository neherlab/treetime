#[cfg(test)]
mod tests {
  use crate::commands::optimize::args::{TreetimeOptimizeArgs, TreetimeOptimizeArgsRaw};
  use crate::commands::optimize::run::run_optimize;
  use clap::Parser;
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use std::fs;
  use tempfile::tempdir;
  use treetime::cancel::NoopCancel;
  use treetime::progress::NoopProgress;

  #[test]
  fn test_tracelog_writes_the_likelihood_of_every_evaluation_as_a_table() -> Result<(), Report> {
    let dir = tempdir()?;
    fs::write(
      dir.path().join("tree.nwk"),
      "((A:0.01,B:0.02):0.01,(C:0.01,D:0.02):0.01)root;\n",
    )?;
    fs::write(
      dir.path().join("aln.fasta"),
      ">A\nACGTACGTAC\n>B\nACGTACGTTC\n>C\nACGAACGTAC\n>D\nACGAACGTAA\n",
    )?;
    let tracelog = dir.path().join("trace.tsv");
    let raw = TreetimeOptimizeArgsRaw::try_parse_from([
      "optimize".to_owned(),
      format!("--tree={}", dir.path().join("tree.nwk").display()),
      format!("--alignment={}", dir.path().join("aln.fasta").display()),
      format!("--output-tracelog={}", tracelog.display()),
      "--max-iter=2".to_owned(),
    ])?;

    run_optimize(
      &TreetimeOptimizeArgs::try_from(raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;

    let content = fs::read_to_string(&tracelog)?;
    let mut lines = content.lines();
    assert_eq!(Some("log_lh\tlog_lh_seq\tlog_lh_indel\tindel_rate"), lines.next());
    assert!(
      lines.next().is_some(),
      "the trace log has a row for the first evaluation"
    );
    Ok(())
  }
}
