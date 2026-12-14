use crate::commands::shared::build_alignment::{BuildAlignment, join_build_alignment};
use crate::commands::shared::sequence_inputs::{AlignmentRecords, TreeSource};
use crate::commands::shared::tree_input::TreeBuild;
use eyre::{Report, WrapErr};
use std::io::Write;
use std::path::PathBuf;
use treetime::build::build_tree::{BuiltTree, TreeBuildProvenance, TreeBuildRequest, build_tree};
use treetime::build::samples::Samples;
use treetime::cancel::Cancel;
use treetime::error::OperationError;
use treetime::progress::{LogSink, StageSink};
use treetime_graph::schedule::GraphSchedule;
use treetime_io::nwk::{NwkNodeComments, NwkParse, NwkWriteOptions, nwk_read, nwk_write_str};
use treetime_utils::io::file::write_file_with;

pub(crate) fn build_input_tree(
  build: &TreeBuild,
  alignments: &[PathBuf],
  records: &AlignmentRecords,
  source: &TreeSource<'_>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<BuiltInputTree, Report> {
  let BuildAlignment { names, seqs } = join_build_alignment(alignments, &records.files)?;
  let BuiltTree {
    tree,
    provenance,
    samples,
  } = build_tree(
    TreeBuildRequest {
      names: &names,
      seqs: &seqs,
      alphabet: &records.alphabet,
      method: build.method.clone(),
      seed: source.seed,
    },
    cancel,
    stages,
    log,
  )
  .map_err(OperationError::into_report)?;
  let text = newick_text(&tree)?;
  if let Some(path) = source.inferred_tree {
    write_file_with(path, |writer| {
      writeln!(writer, "{text}").wrap_err("When writing the built tree")
    })
    .wrap_err_with(|| format!("When writing the built tree to '{}'", path.display()))?;
  }
  Ok(BuiltInputTree {
    tree: nwk_read(text.as_bytes())?,
    provenance,
    samples,
  })
}

pub(crate) struct BuiltInputTree {
  pub(crate) tree: NwkParse,
  pub(crate) provenance: TreeBuildProvenance,
  pub(crate) samples: Option<Samples>,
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
