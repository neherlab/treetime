#[cfg(test)]
mod tests {
  use crate::commands::ancestral::args::{TreetimeAncestralArgs, TreetimeAncestralArgsRaw};
  use crate::commands::ancestral::run::run_ancestral_reconstruction;
  use crate::commands::optimize::args::{TreetimeOptimizeArgs, TreetimeOptimizeArgsRaw};
  use crate::commands::optimize::run::run_optimize;
  use crate::commands::shared::alignment::AlignmentArgs;
  use crate::commands::shared::model::{GtrModelNameCli, ModelArgs};
  use crate::commands::shared::output_args::OutputCoreArgs;
  use crate::commands::shared::reconstructed_fasta::ReconstructedFastaOutputArgs;
  use crate::commands::shared::representation::{RepresentationArgs, RepresentationCli};
  use crate::commands::shared::tree_builder::{BuildTreeArgs, TreeBuilderArgs, TreeBuilderCli};
  use crate::commands::shared::tree_input::TreeArgs;
  use clap::Parser;
  use eyre::{Report, WrapErr};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::Value;
  use std::path::{Path, PathBuf};
  use tempfile::tempdir;
  use treetime::cancel::NoopCancel;
  use treetime::progress::NoopProgress;
  use treetime_utils::assert_error;
  use treetime_utils::io::fs::read_file_to_string;
  use treetime_utils::io::json::json_value_read_str;

  const ALIGNMENT: &str = "\
>s1\nACGTACGTACGTNNNNACGTACGTACGTACGTACGTACGT
>s2\nACGTACGTACGTACGTACGTACGTACGAACGTACGTACGT
>s3\nACGTACCTACGTACGTACGT----ACGAACGTACGTACGT
>s4\nNNNNNNNNACGTACGTACGTACGTACGAACGTACGTACGA
>s5\nACGTACCTACGTACGTACGTACGTACGTACGTACGTRCGT
>s6\nACGTACCTACGTACGTACGTACGTACGTACGTNNNNNNNN
>s7\nACTTACGTACGTACGTACGTACGTACGTACGTACGTACGT
>s8\nACTTACGTACGTACGTACGT----ACGTACGTACGTACGT
>s9\nACTTACGTACGTACGGACGTACGTACGTACGTACGTANNN
>s10\nACTTACGTACGTACGGACGTACGTACGTACGTACGTACGT
";

  #[rustfmt::skip]
  #[rstest]
  #[case::parsimony_sparse(TreeBuilderCli::NativeParsimony, RepresentationCli::Sparse)]
  #[case::parsimony_dense( TreeBuilderCli::NativeParsimony, RepresentationCli::Dense)]
  #[case::nj_sparse(       TreeBuilderCli::NativeNj,        RepresentationCli::Sparse)]
  #[trace]
  fn test_build_tree_reconstructs_as_the_run_on_the_written_tree(
    #[case] method: TreeBuilderCli,
    #[case] representation: RepresentationCli,
  ) -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating a temporary directory")?;
    let fasta = dir.path().join("aln.fasta");
    std::fs::write(&fasta, ALIGNMENT).wrap_err("When writing the alignment fixture")?;
    let built_tree = dir.path().join("inferred.nwk");

    let built = run(dir.path(), "built", &fasta, representation, Input::Build(method, built_tree.clone()))?;
    let given = run(dir.path(), "given", &fasta, representation, Input::Tree(built_tree))?;

    assert_eq!(given, built, "the samples of the build give the reconstruction of the alignment on the same tree");
    Ok(())
  }

  #[test]
  fn test_build_tree_optimizes_as_the_run_on_the_written_tree() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating a temporary directory")?;
    let fasta = dir.path().join("aln.fasta");
    std::fs::write(&fasta, ALIGNMENT).wrap_err("When writing the alignment fixture")?;
    let built_tree = dir.path().join("inferred.nwk");

    let built = optimize(
      dir.path(),
      "built",
      &fasta,
      Input::Build(TreeBuilderCli::NativeParsimony, built_tree.clone()),
    )?;
    let given = optimize(dir.path(), "given", &fasta, Input::Tree(built_tree))?;

    assert_eq!(
      given, built,
      "the samples of the build give the optimized tree of the alignment on the same tree"
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::two_files(       &["--alignment={dir}/aln.fasta", "--alignment={dir}/aln.fasta"],                                  "--build-tree builds the tree from one alignment file: give one file with --alignment")]
  #[case::partition_rules( &["--alignment={path: {dir}/aln.fasta, partitions: [{codon_positions: [[1, 2], [3]]}]}"],        "--build-tree takes the whole alignment as one partition: leave out the partition rules")]
  #[trace]
  fn test_build_tree_takes_one_partition(#[case] alignments: &[&str], #[case] expected: &str) -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating a temporary directory")?;
    std::fs::write(dir.path().join("aln.fasta"), ALIGNMENT).wrap_err("When writing the alignment fixture")?;
    let dir = dir.path().display().to_string();
    let args = ["ancestral", "--build-tree", "--tree-builder=native-parsimony", "--output-sequences={dir}/out.fasta"]
      .into_iter()
      .map(|arg| arg.replace("{dir}", &dir))
      .chain(alignments.iter().map(|alignment| alignment.replace("{dir}", &dir)));
    let run = || -> Result<(), Report> {
      let args = TreetimeAncestralArgs::try_from(TreetimeAncestralArgsRaw::try_parse_from(args)?)?;
      run_ancestral_reconstruction(&args, &NoopCancel, &NoopProgress, &NoopProgress)
    };
    assert_error!(run(), expected);
    Ok(())
  }

  enum Input {
    Build(TreeBuilderCli, PathBuf),
    Tree(PathBuf),
  }

  fn inputs(input: Input) -> (Option<PathBuf>, BuildTreeArgs) {
    match input {
      Input::Build(method, path) => (
        None,
        BuildTreeArgs {
          build_tree: true,
          tree_builder: TreeBuilderArgs {
            tree_builder: Some(method),
            ..TreeBuilderArgs::default()
          },
          output_inferred_tree_nwk: Some(path),
        },
      ),
      Input::Tree(path) => (Some(path), BuildTreeArgs::default()),
    }
  }

  fn optimize(dir: &Path, label: &str, fasta: &Path, input: Input) -> Result<(Value, String), Report> {
    let node_data = dir.join(format!("{label}.json"));
    let tree_out = dir.join(format!("{label}.nwk"));
    let (tree, build) = inputs(input);
    let args = TreetimeOptimizeArgs::try_from(TreetimeOptimizeArgsRaw {
      alignment: AlignmentArgs {
        alignment: vec![fasta.to_path_buf().into()],
      },
      tree: TreeArgs { tree },
      build,
      representation: RepresentationArgs {
        representation: Some(RepresentationCli::Sparse),
      },
      output_node_data: Some(node_data.clone()),
      output: OutputCoreArgs {
        output_tree_nwk: Some(tree_out.clone()),
        ..OutputCoreArgs::default()
      },
      ..TreetimeOptimizeArgsRaw::default()
    })?;
    run_optimize(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;
    Ok((
      without_input_records(read_file_to_string(&node_data)?)?,
      read_file_to_string(&tree_out)?,
    ))
  }

  fn without_input_records(text: String) -> Result<Value, Report> {
    let mut value = json_value_read_str(text)?;
    if let Some(fields) = value.as_object_mut() {
      fields.remove("tree_build");
      fields.remove("alignment");
      fields.remove("input_tree");
    }
    Ok(value)
  }

  fn run(
    dir: &Path,
    label: &str,
    fasta: &Path,
    representation: RepresentationCli,
    input: Input,
  ) -> Result<(Value, String, String), Report> {
    let node_data = dir.join(format!("{label}.json"));
    let sequences = dir.join(format!("{label}.fasta"));
    let tree_out = dir.join(format!("{label}.nwk"));
    let (tree, build) = inputs(input);
    let args = TreetimeAncestralArgs::try_from(TreetimeAncestralArgsRaw {
      alignment: AlignmentArgs {
        alignment: vec![fasta.to_path_buf().into()],
      },
      tree: TreeArgs { tree },
      build,
      model_args: ModelArgs {
        model: Some(GtrModelNameCli::Infer),
        ..ModelArgs::default()
      },
      representation: RepresentationArgs {
        representation: Some(representation),
      },
      output_node_data: Some(node_data.clone()),
      reconstructed_fasta_output: ReconstructedFastaOutputArgs {
        output_sequences: Some(sequences.clone()),
      },
      output: OutputCoreArgs {
        output_tree_nwk: Some(tree_out.clone()),
        ..OutputCoreArgs::default()
      },
      ..TreetimeAncestralArgsRaw::default()
    })?;
    run_ancestral_reconstruction(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;
    Ok((
      without_input_records(read_file_to_string(&node_data)?)?,
      read_file_to_string(&sequences)?,
      read_file_to_string(&tree_out)?,
    ))
  }
}
