#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::error::OperationError;
  use crate::gtr::get_gtr::{BranchLengthUnit, ClockOutput};
  use crate::progress::NoopProgress;
  use crate::test_utils::{
    RecordingLog, RecordingSeqSink, TestDataset, flu20_timetree_input, marginal_timetree_params,
  };
  use crate::timetree;
  use crate::timetree::params::TimetreeParams;
  use eyre::Report;
  use helpers::{ancestral_output, document_of, sequences_by_node, single_log_lh, with_lengths};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_graph::key_map::EdgeMap;
  use treetime_io::nwk::nwk_read;
  use treetime_utils::pretty_assert_abs_diff_eq;

  const POWER_OF_TWO_CLOCK_RATE: f64 = 1.0 / 1024.0;

  #[rustfmt::skip]
  #[rstest]
  #[case::dense_with_confidence(    true,  true )]
  #[case::sparse_with_confidence(   false, true )]
  #[case::dense_without_confidence( true,  false)]
  #[case::sparse_without_confidence(false, false)]
  #[trace]
  fn test_model_document_on_the_time_tree_reproduces_the_timetree_reconstruction(
    #[case] dense: bool,
    #[case] confidence: bool,
  ) -> Result<(), Report> {
    let params = TimetreeParams {
      dense: Some(dense),
      confidence,
      max_iter: 2,
      include_leaves: true,
      sequence_outputs_requested: true,
      ..marginal_timetree_params()
    };
    let mut timetree_sink = RecordingSeqSink::default();
    let timetree = timetree::pipeline::run(
      &params,
      flu20_timetree_input()?,
      None,
      Some(&mut timetree_sink),
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )
    .map_err(OperationError::into_report)?;
    let clock = ClockOutput { rate: timetree.clock_model.clock_rate(), relaxed: false };
    let document = document_of(&timetree.alignments, &timetree.partitions, clock);
    let log = RecordingLog::default();

    let (ancestral, ancestral_sink) = ancestral_output(
      Some(&document),
      BranchLengthUnit::Years,
      &timetree.graph,
      &timetree.names,
      &timetree.date_branch_lengths,
      dense,
      &log,
    )?;

    assert_eq!(sequences_by_node(timetree_sink), sequences_by_node(ancestral_sink));
    pretty_assert_abs_diff_eq!(single_log_lh(&timetree.partitions), single_log_lh(&ancestral.partitions), epsilon = 1e-10);
    assert_eq!(Vec::<String>::new(), log.warnings());
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::dense( true )]
  #[case::sparse(false)]
  #[trace]
  fn test_model_document_converts_a_tree_in_years_with_its_clock_rate(#[case] dense: bool) -> Result<(), Report> {
    let parsed = nwk_read(TestDataset::Flu20.tree().as_bytes())?;
    let zero_edge = parsed.branch_lengths.iter().map(|(key, _)| key).next().expect("the tree has edges");
    let divergence = with_lengths(&parsed.branch_lengths, |key, length| (key == zero_edge).then_some(0.0).or(length));
    let (fitted, _) = ancestral_output(
      None,
      BranchLengthUnit::SubstitutionsPerSite,
      &parsed.graph,
      &parsed.names,
      &divergence,
      dense,
      &RecordingLog::default(),
    )?;
    let document = document_of(
      &fitted.alignments,
      &fitted.partitions,
      ClockOutput { rate: POWER_OF_TWO_CLOCK_RATE, relaxed: false },
    );
    let years = with_lengths(&divergence, |_, length| length.map(|length| length / POWER_OF_TWO_CLOCK_RATE));

    let run = |unit, lengths: &EdgeMap<Option<f64>>| {
      ancestral_output(Some(&document), unit, &parsed.graph, &parsed.names, lengths, dense, &RecordingLog::default())
    };
    let (expected, expected_sink) = run(BranchLengthUnit::SubstitutionsPerSite, &divergence)?;
    let (actual, actual_sink) = run(BranchLengthUnit::Years, &years)?;

    assert_eq!(sequences_by_node(expected_sink), sequences_by_node(actual_sink));
    assert_eq!(
      single_log_lh(&expected.partitions).to_bits(),
      single_log_lh(&actual.partitions).to_bits(),
      "the tree in years reconstructs on the same lengths as the divergence tree, so the log-likelihoods are bit-equal"
    );
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::ancestral::params::{AncestralParams, MethodAncestral};
    use crate::ancestral::pipeline::{self, AncestralOutput};
    use crate::cancel::NoopCancel;
    use crate::error::OperationError;
    use crate::gtr::get_gtr::{AlignmentModel, BranchLengthUnit, ClockOutput, GtrModel};
    use crate::gtr::model_document::DocumentPlans;
    use crate::gtr::model_document::{DocumentModels, DocumentPartition};
    use crate::partition::marginal::sample::SampleMode;
    use crate::partition::resolve::AlignmentLabel;
    use crate::partition::result::{AlignmentResult, PartitionResult};
    use crate::partition::split::SequenceInput;
    use crate::progress::{LogSink, NoopProgress};
    use crate::seq::alignment::{AncestralInput, EdgeSeqInput};
    use crate::seq::sink::SeqStream;
    use crate::test_utils::{RecordingSeqSink, TestDataset, leaf_seq_inputs, sequence_source};
    use eyre::Report;
    use std::collections::BTreeMap;
    use treetime_graph::edge::GraphEdgeKey;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::EdgeMap;
    use treetime_graph::node::GraphNodeKey;
    use treetime_graph::node_names::NodeNames;
    use treetime_primitives::Seq;

    pub(super) fn document_of(
      alignments: &[AlignmentResult],
      partitions: &[PartitionResult],
      clock: ClockOutput,
    ) -> DocumentModels {
      DocumentModels {
        branch_length_unit: BranchLengthUnit::SubstitutionsPerSite,
        clock: Some(clock),
        share_groups: vec![],
        alignments: alignments
          .iter()
          .map(|alignment| AlignmentModel {
            alignment: alignment.number,
            path: alignment.path.clone(),
            sites: alignment.length,
            indel_rate: alignment.indel_rate,
          })
          .collect(),
        partitions: partitions
          .iter()
          .map(|partition| DocumentPartition {
            number: partition.number,
            name: partition.name.clone(),
            alignment: partition.alignment,
            site_ranges: partition.site_ranges.clone(),
            model_name: partition.model_name,
            model: partition.model.clone().expect("a marginal run reports its model"),
          })
          .collect(),
      }
    }

    pub(super) fn ancestral_output(
      document: Option<&DocumentModels>,
      tree_unit: BranchLengthUnit,
      graph: &Graph,
      names: &NodeNames,
      lengths: &EdgeMap<Option<f64>>,
      dense: bool,
      log: &dyn LogSink,
    ) -> Result<(AncestralOutput, RecordingSeqSink), Report> {
      let source = sequence_source(
        Alphabet::default(),
        leaf_seq_inputs(graph, names, TestDataset::Flu20.alignment()?),
      )?;
      let (sequences, lengths) = match document {
        Some(document) => {
          let label = AlignmentLabel { number: 1, name: None };
          let DocumentPlans { plans, share_groups } = document.partition_plans(&[label], &[source.length], None)?;
          let sequences = SequenceInput {
            alignments: vec![source],
            partitions: plans,
            share_groups,
          };
          (sequences, document.tree_branch_lengths(tree_unit, lengths)?)
        },
        None => (
          SequenceInput::whole_alignments(vec![source], &GtrModel::Infer)?,
          lengths.clone(),
        ),
      };
      let input = AncestralInput {
        graph: graph.clone(),
        edges: lengths
          .into_iter()
          .map(|(key, branch_length)| (key, EdgeSeqInput { branch_length }))
          .collect(),
        sequences,
        scopes: None,
      };
      let params = AncestralParams {
        method: MethodAncestral::Marginal,
        dense: Some(dense),
        include_leaves: true,
        report_ambiguous: true,
        impute_missing_data: false,
        seed: 0,
        sample_from_profile: SampleMode::Argmax,
      };
      let mut sink = RecordingSeqSink::default();
      let output = pipeline::run(
        &params,
        input,
        Some(SeqStream::new(&mut sink, names)),
        &NoopCancel,
        &NoopProgress,
        log,
      )
      .map_err(OperationError::into_report)?;
      Ok((output, sink))
    }

    pub(super) fn with_lengths(
      lengths: &EdgeMap<Option<f64>>,
      length: impl Fn(GraphEdgeKey, Option<f64>) -> Option<f64>,
    ) -> EdgeMap<Option<f64>> {
      lengths.iter().map(|(key, value)| (key, length(key, *value))).collect()
    }

    pub(super) fn sequences_by_node(sink: RecordingSeqSink) -> BTreeMap<GraphNodeKey, (bool, Seq)> {
      sink
        .items
        .into_iter()
        .map(|(key, emitted, seq)| (key, (emitted, seq)))
        .collect()
    }

    pub(super) fn single_log_lh(partitions: &[PartitionResult]) -> f64 {
      let [partition] = partitions else {
        panic!("one alignment gives one partition, got {}", partitions.len());
      };
      partition
        .log_lh
        .expect("a marginal reconstruction reports its log-likelihood")
        .value()
    }
  }
}
