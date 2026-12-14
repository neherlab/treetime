use crate::commands::shared::build_alignment::{BuildAlignment, join_build_alignment, stream_build_alignment};
use crate::commands::shared::sequence_inputs::{AlignmentRecords, SequenceInputs, TreeSource};
use crate::commands::shared::tree_input::TreeBuild;
use eyre::{Report, WrapErr};
use std::io::Write;
use std::sync::Arc;
use treetime::alphabet::alphabet::Alphabet;
use treetime::build::build_tree::{BuiltTree, TreeBuildProvenance, TreeBuildRequest, build_tree, build_tree_streamed};
use treetime::cancel::Cancel;
use treetime::error::OperationError;
use treetime::progress::{LogSink, StageSink};
use treetime_graph::schedule::GraphSchedule;
use treetime_io::nwk::{NwkNodeComments, NwkParse, NwkWriteOptions, nwk_read, nwk_write_str};
use treetime_utils::io::file::write_file_with;

pub(crate) fn build_input_tree(
  build: &TreeBuild,
  sequences: &SequenceInputs,
  source: &TreeSource<'_>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<BuiltInputTree, Report> {
  let (
    BuiltTree {
      tree,
      provenance,
      samples,
    },
    records,
  ) = match sequences.alignments.as_slice() {
    [path] if build.method.method().is_native() => {
      let alphabet = Alphabet::new(sequences.alphabet.unwrap_or_default())?;
      let (built, descs) = stream_build_alignment(path, &alphabet, sequences.gap_fill, log, |records| {
        build_tree_streamed(records, &alphabet, &build.method, source.seed, cancel, stages, log)
          .map_err(OperationError::into_report)
      })?;
      let records = AlignmentRecords {
        alphabet,
        files: vec![],
        built: true,
        samples: None,
        descs,
      };
      (built, records)
    },
    alignments => {
      let mut records = sequences.read_records()?;
      let BuildAlignment { names, seqs } = join_build_alignment(alignments, &records.files)?;
      let built = build_tree(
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
      records.built = true;
      (built, records)
    },
  };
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
    records: AlignmentRecords {
      samples: samples.map(Arc::new),
      ..records
    },
  })
}

pub(crate) struct BuiltInputTree {
  pub(crate) tree: NwkParse,
  pub(crate) provenance: TreeBuildProvenance,
  pub(crate) records: AlignmentRecords,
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
