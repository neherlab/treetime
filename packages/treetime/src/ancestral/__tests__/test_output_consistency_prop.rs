#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::ancestral::__tests__::prop_generators::input::{MarginalTestInput, arb_marginal_input_small};
  use crate::ancestral::params::{AncestralParams, MethodAncestral};
  use crate::ancestral::pipeline::{AncestralOutput, run};
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{GtrModel, JC69Params, jc69};
  use crate::make_report;
  use crate::partition::marginal::sample::SampleMode;
  use crate::partition::result::AlignmentSequences;
  use crate::progress::NoopProgress;
  use crate::seq::alignment::{SequenceSource, pair_leaf_sequences};
  use crate::test_utils::{RecordingSeqSink, ancestral_input_for_tree};
  use eyre::Report;
  use proptest::prelude::{ProptestConfig, any, proptest};
  use proptest::test_runner::{RngSeed, TestCaseError};
  use treetime_graph::key_map::NodeMap;

  use std::path::PathBuf;

  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{AlignmentRecord, Seq};

  const RECONSTRUCTIONS: [(MethodAncestral, Option<bool>, SampleMode); 7] = [
    (MethodAncestral::Parsimony, None, SampleMode::Argmax),
    (MethodAncestral::Marginal, Some(true), SampleMode::Argmax),
    (MethodAncestral::Marginal, Some(true), SampleMode::Root),
    (MethodAncestral::Marginal, Some(true), SampleMode::All),
    (MethodAncestral::Marginal, Some(false), SampleMode::Argmax),
    (MethodAncestral::Marginal, Some(false), SampleMode::Root),
    (MethodAncestral::Marginal, Some(false), SampleMode::All),
  ];

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 40,
      rng_seed: RngSeed::Fixed(20_261_221),
      ..ProptestConfig::default()
    })]

    #[test]
    fn test_prop_output_root_and_mutations_rebuild_streamed_sequences(
      input in arb_marginal_input_small(),
      reconstruction in 0..RECONSTRUCTIONS.len(),
      impute in any::<bool>(),
      include_leaves in any::<bool>(),
      seed in any::<u64>(),
    ) {
      let (method, dense, sample_from_profile) = RECONSTRUCTIONS[reconstruction];
      let params = AncestralParams {
        method,
        dense,
        include_leaves,
        report_ambiguous: true,
        impute_missing_data: impute,
        seed,
        sample_from_profile,
      };
      helpers::check_streamed_sequences(&input, &params)?;
    }
  }

  #[test]
  fn test_output_unknown_tip_runs_rebuild_streamed_sequences() -> Result<(), Report> {
    let input = MarginalTestInput {
      newick: "(T3:0.001,(T2:0.11096882221889347,(T0:0.001,T1:0.1):0.026755796884514776):0.001)root:0.001;".to_owned(),
      alignment: [
        ("T0", "TATTGTN"),
        ("T1", "NNCAAAC"),
        ("T2", "GCGATAG"),
        ("T3", "CTCT-TT"),
      ]
      .into_iter()
      .map(|(name, seq)| {
        Ok(AlignmentRecord {
          name: name.to_owned(),
          seq: Seq::try_from_str(seq)?,
        })
      })
      .collect::<Result<_, Report>>()?,
      gtr: jc69(JC69Params::default())?,
      n_taxa: 4,
      seq_len: 7,
    };
    let params = AncestralParams {
      method: MethodAncestral::Marginal,
      dense: Some(true),
      include_leaves: false,
      report_ambiguous: true,
      impute_missing_data: false,
      seed: 0,
      sample_from_profile: SampleMode::All,
    };
    helpers::check_streamed_sequences(&input, &params).map_err(|error| make_report!("{error}"))
  }

  mod helpers {
    use super::{
      AlignmentRecord, AlignmentSequences, Alphabet, AncestralOutput, AncestralParams, GtrModel, JC69Params,
      MarginalTestInput, NodeMap, NoopCancel, NoopProgress, PathBuf, RecordingSeqSink, Report, Seq, SequenceSource,
      TestCaseError, ancestral_input_for_tree, nwk_read, pair_leaf_sequences, run,
    };
    use crate::seq::sink::SeqStream;
    use proptest::prop_assert_eq;
    use treetime_graph::edge::GraphEdgeKey;

    pub(super) fn check_streamed_sequences(
      input: &MarginalTestInput,
      params: &AncestralParams,
    ) -> Result<(), TestCaseError> {
      let (sink, output) = run_recorded(input, params).map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
      let graph = &output.graph;
      let [result] = output.alignments.as_slice() else {
        return Err(TestCaseError::fail("one alignment gives one result"));
      };
      let sequences = result
        .sequences
        .as_ref()
        .ok_or_else(|| TestCaseError::fail("no sequences"))?;
      let alphabet = Alphabet::default();
      let streamed: NodeMap<Seq> = sink.items.iter().map(|(key, _, seq)| (*key, seq.clone())).collect();
      let root_key = graph
        .root_key()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;

      prop_assert_eq!(graph.num_nodes(), sink.items.len());
      prop_assert_eq!(&streamed[&root_key], &sequences.root_sequence);
      for edge in graph.get_edges() {
        let parent = &streamed[&edge.source()];
        let child = &streamed[&edge.target()];
        let rebuilt = apply_substitutions(parent, sequences, edge.key())?;
        for pos in 0..parent.len() {
          if !alphabet.is_gap(parent[pos]) && !alphabet.is_gap(child[pos]) {
            prop_assert_eq!(child[pos], rebuilt[pos], "edge {:?} position {}", edge.key(), pos);
          }
        }
      }
      Ok(())
    }

    fn run_recorded(
      input: &MarginalTestInput,
      params: &AncestralParams,
    ) -> Result<(RecordingSeqSink, AncestralOutput), Report> {
      let nwk_parsed = nwk_read(input.newick.as_bytes())?;
      let names = nwk_parsed.names.clone();
      let alphabet = Alphabet::default();
      let alignment: Vec<AlignmentRecord> = input.alignment.clone();
      let sequences = pair_leaf_sequences(&nwk_parsed.graph, &names, alignment).sequences;
      let length = sequences.common_length()?;
      let mask = sequences.mask(length, &alphabet);
      let source = SequenceSource {
        path: PathBuf::from("aln.fasta"),
        alphabet,
        length,
        nodes: sequences.nodes,
        mask,
        samples: None,
      };
      let ancestral_input = ancestral_input_for_tree(nwk_parsed, vec![source], &GtrModel::JC69(JC69Params::default()))?;
      let mut sink = RecordingSeqSink::default();
      let output = run(
        params,
        ancestral_input,
        Some(SeqStream::new(&mut sink, &names)),
        &NoopCancel,
        &NoopProgress,
        &NoopProgress,
      )
      .map_err(|error| error.into_report())?;
      Ok((sink, output))
    }

    fn apply_substitutions(
      parent: &Seq,
      sequences: &AlignmentSequences,
      edge_key: GraphEdgeKey,
    ) -> Result<Seq, TestCaseError> {
      let mut rebuilt = parent.clone();
      for sub in sequences.edge_mutations[&edge_key]
        .iter()
        .flat_map(|m| m.event.substitutions())
      {
        prop_assert_eq!(
          parent[sub.pos()],
          sub.reff(),
          "substitution {} must start from the parent state",
          sub
        );
        rebuilt[sub.pos()] = sub.qry();
      }
      Ok(rebuilt)
    }
  }
}
