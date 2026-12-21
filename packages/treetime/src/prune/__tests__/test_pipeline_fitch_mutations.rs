#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::build::samples::Samples;
  use crate::cancel::NoopCancel;
  use crate::partition::result::AlignmentSequences;
  use crate::progress::NoopProgress;
  use crate::prune::pipeline::{PruneInput, PruneOutput, PruneParams, run};
  use crate::seq::alignment::SequenceSource;
  use crate::seq::mutation::{Mutation, MutationTrack, Sub};
  use crate::test_utils::find_edge_key;
  use crate::test_utils::leaf_seq_inputs;
  use crate::test_utils::whole_layouts;
  use eyre::Report;
  use helpers::*;
  use itertools::Itertools;
  use maplit::{btreemap, btreeset};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use std::path::PathBuf;
  use std::sync::Arc;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{AlignmentRecord, AsciiChar, Seq};
  use treetime_utils::assert_error;

  #[rstest]
  #[case::sequences(Leaves::Sequences)]
  #[case::encoded_samples(Leaves::Samples)]
  #[trace]
  fn test_prune_pipeline_edge_mutations_are_hand_derived_fitch_substitutions(
    #[case] leaves: Leaves,
  ) -> Result<(), Report> {
    let output = run_prune_empty(leaves)?;
    let actual = edge_mutations_by_name(&output)?;
    let expected = btreemap! {
      ("root", "AB") => vec![sub(b'G', 3, b'T')?],
      ("root", "C")  => vec![sub(b'A', 0, b'T')?],
      ("root", "D")  => vec![],
      ("AB", "A")    => vec![],
      ("AB", "B")    => vec![sub(b'C', 1, b'G')?],
    };
    assert_eq!((5, expected), (output.graph.get_edges().count(), actual));
    Ok(())
  }

  #[rstest]
  #[case::sequences(Leaves::Sequences)]
  #[case::encoded_samples(Leaves::Samples)]
  #[trace]
  fn test_prune_pipeline_root_sequence_is_hand_derived_fitch_root(#[case] leaves: Leaves) -> Result<(), Report> {
    let output = run_prune_empty(leaves)?;
    assert_eq!(Seq::try_from_str("ACGG")?, only_sequences(&output).root_sequence);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::samples_and_sequences(Leaves::SamplesAndSequences, "The alignment gives both encoded samples and the sequence of 'A': give each leaf one source")]
  #[case::leaf_without_sample(  Leaves::SamplesWithoutD,     "The tree has the leaf 'D', but the encoded alignment has no sample of that name")]
  #[trace]
  fn test_prune_pipeline_rejects_unbound_encoded_leaves(#[case] leaves: Leaves, #[case] expected: &str) {
    assert_error!(run_prune_empty(leaves), expected);
  }

  #[test]
  fn test_prune_pipeline_mutation_count_equals_fitch_parsimony_score() -> Result<(), Report> {
    let output = run_prune_empty(Leaves::Sequences)?;
    let total: usize = edge_mutations_by_name(&output)?.values().map(Vec::len).sum();
    assert_eq!(3, total);
    Ok(())
  }

  mod helpers {
    use super::*;

    #[derive(Clone, Copy, Debug)]
    pub(super) enum Leaves {
      Sequences,
      Samples,
      SamplesAndSequences,
      SamplesWithoutD,
    }

    pub(super) fn run_prune_empty(leaves: Leaves) -> Result<PruneOutput, Report> {
      let parsed = nwk_read(b"(((A:0.1,B:0.1)AB:0.1,C:0.1)ABC:0.1,D:0.1)root;".as_slice())?;
      let names = parsed.names.clone();
      let sequences = vec![
        record("A", "ACGT")?,
        record("B", "AGGT")?,
        record("C", "TCGG")?,
        record("D", "ACGG")?,
      ];
      let params = PruneParams {
        prune_short: None,
        prune_empty: true,
        merge_shared_mutations: false,
        node_keys: btreeset! {},
      };
      let alphabet = Alphabet::new(AlphabetName::Nuc)?;
      let encode = |records: &[AlignmentRecord]| -> Result<_, Report> {
        let records = records.iter().map(|record| Ok((record.name.clone(), &record.seq)));
        Ok(Some(Arc::new(Samples::encode(records, &alphabet, &NoopCancel)?)))
      };
      let (nodes, samples) = match leaves {
        Leaves::Sequences => (leaf_seq_inputs(&parsed.graph, &names, sequences), None),
        Leaves::Samples => (leaf_seq_inputs(&parsed.graph, &names, vec![]), encode(&sequences)?),
        Leaves::SamplesAndSequences => {
          let samples = encode(&sequences)?;
          (leaf_seq_inputs(&parsed.graph, &names, sequences), samples)
        },
        Leaves::SamplesWithoutD => (leaf_seq_inputs(&parsed.graph, &names, vec![]), encode(&sequences[..3])?),
      };
      let source = SequenceSource {
        path: PathBuf::from("aln.fasta"),
        alphabet,
        length: 4,
        nodes,
        mask: vec![false; 4],
        samples,
      };
      let input = PruneInput {
        graph: parsed.graph,
        names,
        layouts: whole_layouts(&[source.length])?,
        alignments: vec![source],
        branch_lengths: parsed.branch_lengths,
      };
      run(&params, input, &NoopCancel, &NoopProgress).map_err(|err| err.into_report())
    }

    pub(super) fn edge_mutations_by_name(
      output: &PruneOutput,
    ) -> Result<BTreeMap<(&'static str, &'static str), Vec<Mutation>>, Report> {
      let edges = [("root", "AB"), ("root", "C"), ("root", "D"), ("AB", "A"), ("AB", "B")];
      edges
        .into_iter()
        .map(|(source, target)| {
          let edge_key = find_edge_key(&output.graph, &output.names, source, target)
            .ok_or_else(|| eyre::eyre!("edge {source}->{target} missing after pruning"))?;
          let mutations = only_sequences(output).edge_mutations[&edge_key].clone();
          Ok(((source, target), mutations))
        })
        .try_collect()
    }

    pub(super) fn only_sequences(output: &PruneOutput) -> &AlignmentSequences {
      let [result] = output.alignments.as_slice() else {
        panic!("one alignment gives one result");
      };
      result.sequences.as_ref().expect("prune with sequences returns them")
    }

    pub(super) fn sub(reff: u8, pos: usize, qry: u8) -> Result<Mutation, Report> {
      Ok(Mutation::substitution(
        MutationTrack::Nucleotide,
        Sub::new(AsciiChar::try_new(reff)?, pos, AsciiChar::try_new(qry)?)?,
      ))
    }

    fn record(name: &str, sequence: &str) -> Result<AlignmentRecord, Report> {
      Ok(AlignmentRecord {
        name: name.to_owned(),
        seq: Seq::try_from_str(sequence)?,
      })
    }
  }
}
