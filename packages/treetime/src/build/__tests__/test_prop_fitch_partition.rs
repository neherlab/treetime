#[cfg(test)]
mod tests {
  use crate::test_utils::TestDataset;
  use eyre::Report;
  use proptest::prelude::{ProptestConfig, proptest};
  use proptest::test_runner::RngSeed;
  use rstest::rstest;

  #[rstest]
  #[case::zika_20(TestDataset::Zika20)]
  #[case::ebola_20(TestDataset::Ebola20)]
  #[case::flu_20(TestDataset::Flu20)]
  #[case::rsv_a_20(TestDataset::RsvA20)]
  fn test_fitch_partition_of_samples_matches_alignment_of_dataset(#[case] dataset: TestDataset) -> Result<(), Report> {
    helpers::check_dataset(dataset)
  }

  #[test]
  fn test_slow_fitch_partition_of_samples_matches_alignment_of_sc2_2844() -> Result<(), Report> {
    helpers::check_dataset(TestDataset::Sc2_2844)
  }

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 200,
      rng_seed: RngSeed::Fixed(20_261_214),
      ..ProptestConfig::default()
    })]

    /// The partition from the samples and the built tree is the one the Fitch passes build from the alignment, without
    /// the sequences of the nodes other than the root, and the sparse marginal reconstruction from it has the same
    /// log-likelihood and imputed sequences
    #[test]
    fn test_prop_fitch_partition_of_samples_matches_alignment(seqs in generators::gen_alignment_with_indels()) {
      helpers::check_partition(&seqs).unwrap();
    }
  }

  mod generators {
    use proptest::prelude::{Just, Strategy, prop, prop_oneof};
    use treetime_primitives::{AsciiChar, Seq};

    /// Random states with gap blocks that random subsets of the samples share, so that the tree carries indels
    pub(super) fn gen_alignment_with_indels() -> impl Strategy<Value = Vec<Seq>> {
      (4_usize..=12, 8_usize..=32)
        .prop_flat_map(|(n_samples, length)| {
          let rows = prop::collection::vec(prop::collection::vec(gen_state(), length), n_samples);
          let blocks = prop::collection::vec(
            (0..length, 1..=length, prop::collection::vec(prop::bool::ANY, n_samples)),
            0..=4,
          );
          (rows, blocks)
        })
        .prop_map(|(mut rows, blocks)| {
          for (start, width, members) in blocks {
            for (row, member) in rows.iter_mut().zip(members) {
              if member {
                let end = (start + width).min(row.len());
                row[start..end].fill(AsciiChar::from_byte_unchecked(b'-'));
              }
            }
          }
          rows.into_iter().map(|row| row.into_iter().collect()).collect()
        })
    }

    fn gen_state() -> impl Strategy<Value = AsciiChar> {
      let state = |byte: u8| Just(AsciiChar::from_byte_unchecked(byte));
      prop_oneof![
        20 => state(b'A'),
        20 => state(b'C'),
        20 => state(b'G'),
        20 => state(b'T'),
        6 => state(b'N'),
        3 => state(b'-'),
        3 => state(b'R'),
        3 => state(b'Y'),
      ]
    }
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::build::fitch_partition::fitch_partition;
    use crate::build::params::NativeParsimonyParams;
    use crate::build::pipeline::build_native_parsimony;
    use crate::build::samples::Samples;
    use crate::cancel::NoopCancel;
    use crate::partition::fitch::partition::PartitionFitch;
    use crate::partition::fitch::passes::create_fitch_partition;
    use crate::partition::marginal::reconstruction::{MarginalReconstruction, SparseReconstruction};
    use crate::progress::NoopProgress;
    use crate::seq::alignment::NodeSeqInput;
    use crate::test_utils::TestDataset;
    use crate::test_utils::make_nonuniform_gtr;
    use eyre::Report;
    use itertools::izip;
    use pretty_assertions::assert_eq;
    use treetime_graph::key_map::{EdgeMap, NodeMap};
    use treetime_graph::schedule::GraphSchedule;
    use treetime_io::nwk::NwkParse;
    use treetime_primitives::{Seq, seq};

    pub(super) fn check_dataset(dataset: TestDataset) -> Result<(), Report> {
      let (names, seqs): (Vec<String>, Vec<Seq>) = dataset
        .alignment()?
        .into_iter()
        .map(|record| (record.name, record.seq))
        .unzip();
      check_named(&names, &seqs)
    }

    pub(super) fn check_partition(seqs: &[Seq]) -> Result<(), Report> {
      let names = (0..seqs.len()).map(|sample| format!("s{sample}")).collect::<Vec<_>>();
      check_named(&names, seqs)
    }

    fn check_named(names: &[String], seqs: &[Seq]) -> Result<(), Report> {
      let alphabet = Alphabet::default();
      let samples = Samples::encode(izip!(names.iter().cloned(), seqs).map(Ok), &alphabet, &NoopCancel)?;
      let native = build_native_parsimony(
        samples,
        &alphabet,
        &NativeParsimonyParams::default(),
        1,
        &NoopCancel,
        &NoopProgress,
      )?;
      let tree = &native.tree;
      let actual = fitch_partition(&native.samples, &tree.graph, &tree.names, &alphabet, &NoopCancel)?;

      let inputs = tree
        .graph
        .get_leaves()
        .map(|leaf| {
          let name = tree.names[leaf.key()].to_owned();
          let sample = names.iter().position(|other| *other == name).unwrap();
          let input = NodeSeqInput {
            name,
            seq: Some(seqs[sample].clone()),
          };
          (leaf.key(), input)
        })
        .collect::<NodeMap<_>>();
      let full = create_fitch_partition(&tree.graph, alphabet, inputs, &NoopCancel)?;
      let mut expected = full.clone();
      let schedule = GraphSchedule::new(&tree.graph)?;
      let root = schedule.preorder()[0];
      for (key, node) in &mut expected.nodes {
        if key != root {
          node.seq.sequence = seq![];
        }
      }
      assert_eq!(expected, actual);
      assert_eq!(marginal(tree, full)?, marginal(tree, actual)?);
      Ok(())
    }

    /// The log-likelihood of the sparse marginal reconstruction from `fitch`, and the imputed sequence of every node
    fn marginal(tree: &NwkParse, fitch: PartitionFitch) -> Result<(f64, Vec<Seq>), Report> {
      let lengths = tree
        .branch_lengths
        .iter()
        .map(|(key, length)| (key, length.unwrap_or_default().max(1e-3)))
        .collect::<EdgeMap<f64>>();
      let (partition, node_states) = fitch.into_marginal_sparse(&tree.graph)?;
      let (reconstruction, log_lh) = SparseReconstruction::seeded(partition, make_nonuniform_gtr()?, node_states)
        .marginal_update(&tree.graph, &lengths, &NoopCancel)?;
      let reconstruction = MarginalReconstruction::Sparse(reconstruction);
      let seqs = tree
        .graph
        .get_nodes()
        .map(|node| reconstruction.node_sequence(&tree.graph, true, node.key()))
        .collect::<Result<_, Report>>()?;
      Ok((log_lh.value(), seqs))
    }
  }
}
