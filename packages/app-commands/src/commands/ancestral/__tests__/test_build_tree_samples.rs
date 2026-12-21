#[cfg(test)]
mod tests {
  use crate::commands::ancestral::args::{TreetimeAncestralArgs, TreetimeAncestralArgsRaw};
  use crate::commands::ancestral::run::run_ancestral_reconstruction;
  use crate::commands::optimize::args::{TreetimeOptimizeArgs, TreetimeOptimizeArgsRaw};
  use crate::commands::optimize::run::run_optimize;
  use crate::commands::shared::alignment::{AlignmentArgs, AlignmentItem, parse_alignment_item};
  use crate::commands::shared::model::{GtrModelNameCli, ModelArgs};
  use crate::commands::shared::output_args::OutputCoreArgs;
  use crate::commands::shared::reconstructed_fasta::ReconstructedFastaOutputArgs;
  use crate::commands::shared::representation::{RepresentationArgs, RepresentationCli};
  use crate::commands::shared::seed::SeedArgs;
  use crate::commands::shared::tree_builder::{BuildTreeArgs, TreeBuilderArgs, TreeBuilderCli};
  use crate::commands::shared::tree_input::TreeArgs;
  use eyre::{Report, WrapErr};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::Value;
  use std::ops::Range;
  use std::path::{Path, PathBuf};
  use tempfile::tempdir;
  use treetime::cancel::NoopCancel;
  use treetime::progress::NoopProgress;
  use treetime_utils::io::fs::read_file_to_string;
  use treetime_utils::io::json::json_value_read_str;

  const SEED: u64 = 1;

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
  #[case::parsimony_sparse(TreeBuilderCli::NativeParsimony, RepresentationCli::Sparse, Layout::OneFile)]
  #[case::parsimony_dense( TreeBuilderCli::NativeParsimony, RepresentationCli::Dense,  Layout::OneFile)]
  #[case::nj_sparse(       TreeBuilderCli::NativeNj,        RepresentationCli::Sparse, Layout::OneFile)]
  #[case::two_files(       TreeBuilderCli::NativeParsimony, RepresentationCli::Sparse, Layout::TwoFiles)]
  #[case::site_partitions( TreeBuilderCli::NativeParsimony, RepresentationCli::Sparse, Layout::SitePartitions)]
  #[trace]
  fn test_build_tree_reconstructs_as_the_run_on_the_written_tree(
    #[case] method: TreeBuilderCli,
    #[case] representation: RepresentationCli,
    #[case] layout: Layout,
  ) -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating a temporary directory")?;
    let alignments = layout.write(dir.path())?;
    let built_tree = dir.path().join("inferred.nwk");

    let built = run(dir.path(), "built", &alignments, representation, Input::Build(method, built_tree.clone()))?;
    let given = run(dir.path(), "given", &alignments, representation, Input::Tree(built_tree))?;

    assert_eq!(given, built, "the build gives the reconstruction of the alignments on the same tree");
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

  #[derive(Clone, Copy, Debug)]
  enum Layout {
    OneFile,
    TwoFiles,
    SitePartitions,
  }

  impl Layout {
    fn write(self, dir: &Path) -> Result<Vec<AlignmentItem>, Report> {
      let path = |name: &str| dir.join(name);
      match self {
        Self::OneFile => {
          std::fs::write(path("aln.fasta"), ALIGNMENT).wrap_err("When writing the alignment fixture")?;
          Ok(vec![path("aln.fasta").into()])
        },
        Self::TwoFiles => {
          std::fs::write(path("left.fasta"), columns(0..20)).wrap_err("When writing the alignment fixture")?;
          std::fs::write(path("right.fasta"), columns(20..40)).wrap_err("When writing the alignment fixture")?;
          Ok(vec![path("left.fasta").into(), path("right.fasta").into()])
        },
        Self::SitePartitions => {
          std::fs::write(path("aln.fasta"), ALIGNMENT).wrap_err("When writing the alignment fixture")?;
          let item = format!(
            "{{path: '{}', partitions: [{{sites: ['1-20']}}, {{}}]}}",
            path("aln.fasta").display()
          );
          Ok(vec![parse_alignment_item(&item).map_err(Report::msg)?])
        },
      }
    }
  }

  fn columns(range: Range<usize>) -> String {
    ALIGNMENT
      .lines()
      .map(|line| {
        if line.starts_with('>') {
          format!("{line}\n")
        } else {
          format!(
            "{}\n",
            line.chars().skip(range.start).take(range.len()).collect::<String>()
          )
        }
      })
      .collect()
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
      seed_args: SeedArgs { seed: Some(SEED) },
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
    alignments: &[AlignmentItem],
    representation: RepresentationCli,
    input: Input,
  ) -> Result<Outputs, Report> {
    let node_data = dir.join(format!("{label}-{{alignment}}.json"));
    let sequences = dir.join(format!("{label}-{{alignment}}.fasta"));
    let tree_out = dir.join(format!("{label}.nwk"));
    let (tree, build) = inputs(input);
    let args = TreetimeAncestralArgs::try_from(TreetimeAncestralArgsRaw {
      alignment: AlignmentArgs {
        alignment: alignments.to_vec(),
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
      output_node_data: Some(node_data),
      reconstructed_fasta_output: ReconstructedFastaOutputArgs {
        output_sequences: Some(sequences),
      },
      output: OutputCoreArgs {
        output_tree_nwk: Some(tree_out.clone()),
        ..OutputCoreArgs::default()
      },
      seed_args: SeedArgs { seed: Some(SEED) },
      ..TreetimeAncestralArgsRaw::default()
    })?;
    run_ancestral_reconstruction(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;
    let per_alignment =
      |alignment: usize, extension: &str| read_file_to_string(dir.join(format!("{label}-{alignment}.{extension}")));
    Ok(Outputs {
      tree: read_file_to_string(&tree_out)?,
      alignments: (1..=alignments.len())
        .map(|alignment| {
          Ok((
            without_input_records(per_alignment(alignment, "json")?)?,
            per_alignment(alignment, "fasta")?,
          ))
        })
        .collect::<Result<_, Report>>()?,
    })
  }

  #[derive(Debug, PartialEq)]
  struct Outputs {
    tree: String,
    alignments: Vec<(Value, String)>,
  }
}
