#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::project_root;
  use crate::commands::timetree::args::{TreetimeTimetreeArgs, TreetimeTimetreeArgsRaw};
  use crate::commands::timetree::run::run_timetree_estimation;
  use clap::Parser;
  use eyre::Report;
  use itertools::Itertools;
  use tempfile::tempdir;
  use treetime::alphabet::alphabet::Alphabet;
  use treetime::cancel::NoopCancel;
  use treetime::gtr::get_gtr::{BranchLengthUnit, ModelOutput};
  use treetime::gtr::model_document::read_model_document;
  use treetime::progress::NoopProgress;
  use treetime_utils::io::json::json_read_file;
  use treetime_utils::pretty_assert_eq;

  #[test]
  fn test_timetree_input_mode_writes_a_readable_model_document() -> Result<(), Report> {
    let out = tempdir()?;
    let data = project_root().join("data/flu/h3n2/20");
    let model_file = out.path().join("model.json");
    let tree = format!("--tree={}", data.join("tree.nwk").display());
    let alignment = format!("--alignment={}", data.join("aln.fasta.xz").display());
    let metadata = format!("--metadata={}", data.join("metadata.tsv").display());
    let output = format!("--output-model={}", model_file.display());
    let argv = vec![
      "timetree",
      &tree,
      &alignment,
      &metadata,
      "--branch-length-mode=input",
      "--max-iter=1",
      "--seed=1",
      &output,
    ];
    let args = TreetimeTimetreeArgs::try_from(TreetimeTimetreeArgsRaw::try_parse_from(argv)?)?;

    run_timetree_estimation(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let document: ModelOutput = json_read_file(&model_file)?;
    let models = read_model_document(document, &Alphabet::default())?;
    pretty_assert_eq!(BranchLengthUnit::SubstitutionsPerSite, models.branch_length_unit);
    let alignments = models
      .partitions
      .iter()
      .map(|partition| partition.alignment)
      .collect_vec();
    pretty_assert_eq!(vec![1], alignments);
    Ok(())
  }
}
