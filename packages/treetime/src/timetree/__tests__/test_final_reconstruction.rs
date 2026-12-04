#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::error::OperationError;
  use crate::optimize::indel::IndelPolicy;
  use crate::optimize::partition_rates::PartitionRates;
  use crate::partition::create::{Representation, segment_inheritances};
  use crate::partition::set::build_inherited_partition_set;
  use crate::partition::split::SplitInput;
  use crate::progress::NoopProgress;
  use crate::test_utils::{TestDataset, marginal_timetree_params, run_dense_marginal, run_sparse_marginal};
  use crate::timetree::params::TimetreeParams;
  use crate::timetree::pipeline;
  use crate::timetree::segments::{SegmentTimetreeParams, run_segment_timetree};
  use eyre::Report;
  use helpers::{
    SEGMENT_CLOCK_RATE, clock_lengths_of_dates, dated_lengths, flu_input, segment_input, segment_sequences,
  };
  use itertools::Itertools;
  use rstest::rstest;
  use treetime_grid::MaxGridPoints;
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[rustfmt::skip]
  #[rstest]
  #[case::dense( true)]
  #[case::sparse(false)]
  #[trace]
  fn test_final_reconstruction_log_lh_belongs_to_the_written_dates(#[case] dense: bool) -> Result<(), Report> {
    let params = TimetreeParams {
      dense: Some(dense),
      max_iter: 2,
      collapse_short_branches: false,
      ..marginal_timetree_params()
    };
    let output = pipeline::run(&params, flu_input()?, None, None, &NoopCancel, &NoopProgress, &NoopProgress)
      .map_err(OperationError::into_report)?;

    let clock_lengths = clock_lengths_of_dates(&output.graph, &output.node_dates, output.clock_model.clock_rate());
    let records = TestDataset::Flu20.alignment()?;
    let model = output.partitions[0].model.clone().expect("a marginal run reports its model");
    let expected = if dense {
      run_dense_marginal(&output.graph, &clock_lengths, &output.names, &records, model)?.0
    } else {
      run_sparse_marginal(&output.graph, &clock_lengths, &output.names, &records, model)?.0
    };

    let actual = output.partitions[0].log_lh.expect("a marginal run reports its log-likelihood").value();
    pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-10);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::dense( true)]
  #[case::sparse(false)]
  #[trace]
  fn test_final_reconstruction_of_segment_trees_log_lh_belongs_to_the_written_dates(
    #[case] dense: bool,
  ) -> Result<(), Report> {
    let params = SegmentTimetreeParams {
      dense: Some(dense),
      indel_policy: IndelPolicy::Include,
      partition_rates: PartitionRates::Estimate,
      clock_rate: SEGMENT_CLOCK_RATE,
      confidence: false,
      max_grid_points: MaxGridPoints::default(),
      cross_parent_messages: false,
      refinement_rounds: 2,
    };
    let (input, scopes) = segment_input()?;
    let output = run_segment_timetree(&params, input, &NoopCancel, &NoopProgress, &NoopProgress)
      .map_err(OperationError::into_report)?;

    let clock_lengths = dated_lengths(&clock_lengths_of_dates(&output.graph, &output.node_dates, SEGMENT_CLOCK_RATE));
    let SplitInput { partitions, models, .. } = segment_sequences(&output.graph, &output.names)?.split()?;
    let inheritances = segment_inheritances(
      Some(&scopes),
      scopes.segment_count(),
      partitions.iter().map(|partition| &partition.data.layout),
    )?;
    let mut oracle = build_inherited_partition_set(
      Representation::resolve(Some(dense)),
      &output.graph,
      partitions,
      inheritances,
      models,
      &clock_lengths,
      &NoopProgress,
    )?;
    let gtrs = output
      .partitions
      .iter()
      .map(|result| result.model.as_ref().expect("a marginal run reports its model").gtr().clone())
      .enumerate()
      .collect_vec();
    oracle.set_gtrs(gtrs)?;
    let (_, expected) = oracle.marginal_update(&output.graph, &clock_lengths)?;

    let actual: f64 = output
      .partitions
      .iter()
      .map(|result| result.log_lh.expect("a marginal run reports its log-likelihood").value())
      .sum();
    pretty_assert_abs_diff_eq!(expected.value(), actual, epsilon = 1e-10);
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::split::SequenceInput;
    use crate::test_utils::{
      NUC_ALPHABET, TestDataset, complete_sequence_source, dates_by_node, leaf_seq_inputs, sequence_source,
    };
    use crate::timetree::pipeline::{TimetreeInput, TimetreeSequences};
    use crate::timetree::segments::SegmentTimetreeInput;
    use eyre::Report;
    use std::fs;
    use std::path::PathBuf;
    use std::sync::Arc;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::{EdgeMap, NodeMap};
    use treetime_graph::node_names::NodeNames;
    use treetime_graph::scope::EdgeScopes;
    use treetime_io::csv::default_name_candidates;
    use treetime_io::dates_csv::metadata_read;
    use treetime_io::fasta::fasta_read_file;
    use treetime_io::nwk::{TREE_DIALECT_DEFAULT, nwk_read};
    use treetime_io::tree::segment_trees_read_files;
    use treetime_primitives::AlignmentRecord;
    use treetime_utils::datetime::options::DateParserOptions;

    pub(super) const SEGMENT_CLOCK_RATE: f64 = 0.005;

    const SEGMENTS: [&str; 3] = ["seg1", "seg2", "seg3"];

    pub(super) fn flu_input() -> Result<TimetreeInput, Report> {
      let parsed = nwk_read(TestDataset::Flu20.tree().as_bytes())?;
      let names = parsed.names.clone();
      let records = TestDataset::Flu20.alignment()?;
      let source = sequence_source(Alphabet::default(), leaf_seq_inputs(&parsed.graph, &names, records))?;
      let dates = dates_by_node(TestDataset::Flu20.dates()?, &parsed.graph, &names);
      Ok(TimetreeInput {
        graph: parsed.graph,
        names,
        sequences: TimetreeSequences::Alignments(SequenceInput::whole_alignments(vec![source], &GtrModel::Infer)?),
        dates: Some(dates),
        branch_lengths: parsed.branch_lengths,
      })
    }

    pub(super) fn segment_input() -> Result<(SegmentTimetreeInput, Arc<EdgeScopes>), Report> {
      let paths = SEGMENTS.map(|segment| toy_path(&format!("tree_{segment}.nwk")));
      let merged = segment_trees_read_files(&paths, TREE_DIALECT_DEFAULT)?;
      let scopes = Arc::new(merged.scopes);
      let sequences = segment_sequences(&merged.graph, &merged.names)?;
      let metadata = fs::read(toy_path("metadata.tsv"))?;
      let table = metadata_read(
        metadata.as_slice(),
        None,
        &['\t'],
        &default_name_candidates(),
        None,
        None,
      )?;
      let dates = dates_by_node(
        table.dates(&DateParserOptions::default())?,
        &merged.graph,
        &merged.names,
      );
      let input = SegmentTimetreeInput {
        graph: merged.graph,
        names: merged.names,
        sequences,
        dates,
        branch_lengths: merged.branch_lengths,
        scopes: Arc::clone(&scopes),
      };
      Ok((input, scopes))
    }

    pub(super) fn segment_sequences(graph: &Graph, names: &NodeNames) -> Result<SequenceInput, Report> {
      let sources = SEGMENTS
        .iter()
        .enumerate()
        .map(|(index, segment)| {
          let records = fasta_read_file(toy_path(&format!("aln_{segment}.fasta")), &*NUC_ALPHABET)?;
          let records = records.into_iter().map(AlignmentRecord::from).collect();
          complete_sequence_source(graph, names, records, &NUC_ALPHABET, &format!("aln_{index}.fasta"))
        })
        .collect::<Result<Vec<_>, Report>>()?;
      SequenceInput::whole_alignments(sources, &GtrModel::Infer)
    }

    pub(super) fn clock_lengths_of_dates(
      graph: &Graph,
      node_dates: &NodeMap<Option<f64>>,
      clock_rate: f64,
    ) -> EdgeMap<Option<f64>> {
      graph
        .get_edges()
        .map(|edge| {
          let parent = node_dates[&edge.source()];
          let child = node_dates[&edge.target()];
          let length = parent
            .zip(child)
            .map(|(parent, child)| clock_rate * (child - parent).max(0.0));
          (edge.key(), length)
        })
        .collect()
    }

    pub(super) fn dated_lengths(lengths: &EdgeMap<Option<f64>>) -> EdgeMap<f64> {
      lengths
        .iter()
        .map(|(key, length)| (key, length.expect("the segment run dates every node")))
        .collect()
    }

    fn toy_path(file: &str) -> PathBuf {
      PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../data/toy/reassortment")
        .join(file)
    }
  }
}
