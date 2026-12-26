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

  #[rstest::rstest]
  #[case::with_indels(false, "sequence-and-indels")]
  #[case::without_indels(true, "sequence")]
  fn test_tracelog_writes_the_likelihood_of_every_evaluation_as_a_table(
    #[case] no_indels: bool,
    #[case] objective: &str,
  ) -> Result<(), Report> {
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
    let mut args = vec![
      "optimize".to_owned(),
      format!("--tree={}", dir.path().join("tree.nwk").display()),
      format!("--alignment={}", dir.path().join("aln.fasta").display()),
      format!("--output-tracelog={}", tracelog.display()),
      "--max-iter=2".to_owned(),
    ];
    if no_indels {
      args.push("--no-indels".to_owned());
    }
    let raw = TreetimeOptimizeArgsRaw::try_parse_from(args)?;

    run_optimize(
      &TreetimeOptimizeArgs::try_from(raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;

    let content = fs::read_to_string(&tracelog)?;
    let mut lines = content.lines();
    let header = "log_lh\tlog_lh_seq\tlog_lh_indel\tindel_rate\tobjective";
    assert_eq!(Some(header), lines.next());
    let rows = lines.collect::<Vec<_>>();
    assert!(rows.len() >= 2);
    for row in rows {
      assert_eq!(Some(objective), row.splitn(5, '\t').nth(4));
    }
    Ok(())
  }
}
