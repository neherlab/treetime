use crate::commands::shared::build_alignment::{
  BuildAlignment, StreamedBuild, join_build_alignment, stream_build_alignment,
};
use crate::commands::shared::sequence_inputs::{
  AlignmentContent, AlignmentRecords, EncodedAlignment, SequenceInputs, TreeSource,
};
use crate::commands::shared::tree_input::TreeBuild;
use eyre::{Report, WrapErr};
use std::io::Write;
use std::path::Path;
use treetime::build::build_tree::{BuiltTree, TreeBuildProvenance, TreeBuildRequest, build_tree, build_tree_streamed};
use treetime::cancel::Cancel;
use treetime::error::OperationError;
use treetime::progress::{LogSink, StageSink};
use treetime_graph::schedule::GraphSchedule;
use treetime_io::nwk::{NwkNodeComments, NwkParse, NwkWriteOptions, nwk_read, nwk_write_str};
use treetime_utils::io::file::write_file_with;
use treetime_utils::make_internal_report;

pub(crate) fn build_input_tree(
  build: &TreeBuild,
  sequences: &SequenceInputs,
  source: &TreeSource<'_>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<BuiltInputTree, Report> {
  let alphabet = sequences.sequence_alphabet()?;
  let (tree, provenance, content, library_input_names) = match sequences.alignments.as_slice() {
    [path] if build.method.method().is_native() => {
      let StreamedBuild {
        built: BuiltTree {
          tree,
          provenance,
          samples,
          ..
        },
        descs,
        n_records,
      } = stream_build_alignment(path, &alphabet, sequences.gap_fill, log, |records| {
        build_tree_streamed(records, &alphabet, &build.method, source.seed, cancel, stages, log)
          .map_err(OperationError::into_report)
      })?;
      let samples = samples.ok_or_else(|| make_internal_report!("The native tree build returned no samples"))?;
      let encoded = EncodedAlignment {
        samples,
        descs,
        n_records,
      };
      (tree, provenance, AlignmentContent::Encoded(encoded), vec![])
    },
    alignments => {
      let files = sequences.read_files(&alphabet)?;
      let BuildAlignment { names, seqs } = join_build_alignment(alignments, &files)?;
      let BuiltTree { tree, provenance, .. } = build_tree(
        TreeBuildRequest {
          names: &names,
          seqs: &seqs,
          alphabet: &alphabet,
          method: build.method.clone(),
          seed: source.seed,
        },
        cancel,
        stages,
        log,
      )
      .map_err(OperationError::into_report)?;
      (tree, provenance, AlignmentContent::Read(files), names)
    },
  };
  Ok(BuiltInputTree {
    tree: roundtrip_built_tree(&tree, &library_input_names, source.inferred_tree)?,
    provenance,
    records: AlignmentRecords { alphabet, content },
  })
}

pub(crate) struct BuiltInputTree {
  pub(crate) tree: NwkParse,
  pub(crate) provenance: TreeBuildProvenance,
  pub(crate) records: AlignmentRecords,
}

fn roundtrip_built_tree(
  tree: &NwkParse,
  input_names: &[String],
  inferred_tree: Option<&Path>,
) -> Result<NwkParse, Report> {
  let text = newick_text(tree)?;
  if let Some(path) = inferred_tree {
    write_file_with(path, |writer| {
      writeln!(writer, "{text}").wrap_err("When writing the built tree")
    })
    .wrap_err_with(|| format!("When writing the built tree to '{}'", path.display()))?;
  }
  let mut parsed = nwk_read(text.as_bytes())?;
  if parsed.graph.num_leaves() < input_names.len() {
    parsed.names.reserve(input_names.iter().map(String::as_str));
  }
  Ok(parsed)
}

fn newick_text(tree: &NwkParse) -> Result<String, Report> {
  let schedule = GraphSchedule::new(&tree.graph)?.into_tree()?;
  nwk_write_str(
    &schedule,
    &tree.names,
    &tree.branch_lengths,
    &NwkWriteOptions::default(),
    &NwkNodeComments::new(),
  )
}

#[cfg(test)]
mod tests {
  use super::roundtrip_built_tree;
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use treetime_io::nwk::nwk_read;
  use treetime_utils::vec_of_owned;

  #[test]
  fn test_roundtrip_built_tree_reserves_removed_names_only_when_reduced() -> Result<(), Report> {
    let built = nwk_read(b"((A:0.1,B:0.1)NODE_0000002:0.1,C:0.1)NODE_0000001;".as_slice())?;
    let all_samples = vec_of_owned!["NODE_0000000", "A", "B", "C"];
    let kept_samples = vec_of_owned!["A", "B", "C"];

    let mut reduced = roundtrip_built_tree(&built, &all_samples, None)?;
    let reduced_added = reduced.graph.add_node();
    reduced.names.name_new_node(reduced_added);

    let mut unreduced = roundtrip_built_tree(&built, &kept_samples, None)?;
    let unreduced_added = unreduced.graph.add_node();
    unreduced.names.name_new_node(unreduced_added);

    assert_eq!(
      ("NODE_0000003", "NODE_0000000"),
      (&reduced.names[reduced_added], &unreduced.names[unreduced_added])
    );
    Ok(())
  }
}
