#[cfg(test)]
mod tests {
  use crate::test_utils::{TestDataset, gen_alignment_with_indels};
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

    #[test]
    fn test_prop_fitch_partition_of_samples_matches_alignment(seqs in gen_alignment_with_indels()) {
      helpers::check_partition(&seqs).unwrap();
    }

    #[test]
    fn test_prop_fitch_partition_subsets_match_sliced_alignment(seqs in gen_alignment_with_indels()) {
      helpers::check_subsets(&seqs).unwrap();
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
    use crate::test_utils::{BuiltPartitions, TestDataset, built_partitions, make_nonuniform_gtr};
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
      let BuiltPartitions {
        tree,
        from_alignment,
        from_samples,
      } = built_partitions(names, seqs)?;
      let mut expected = from_alignment.clone();
      let schedule = GraphSchedule::new(&tree.graph)?;
      let root = schedule.preorder()[0];
      for (key, node) in &mut expected.nodes {
        if key != root {
          node.seq.sequence = seq![];
        }
      }
      assert_eq!(expected, from_samples);
      assert_eq!(marginal(&tree, from_alignment)?, marginal(&tree, from_samples)?);
      Ok(())
    }

    pub(super) fn check_subsets(seqs: &[Seq]) -> Result<(), Report> {
      let len = seqs[0].len();
      if len < 4 {
        return Ok(());
      }
      let alphabet = Alphabet::default();
      let names: Vec<String> = (0..seqs.len()).map(|i| format!("s{i}")).collect();
      let samples = Samples::encode(izip!(names.iter().cloned(), seqs).map(Ok), &alphabet, &NoopCancel)?;
      let native = build_native_parsimony(
        samples,
        &alphabet,
        &NativeParsimonyParams::default(),
        1,
        None,
        &NoopCancel,
        &NoopProgress,
        &NoopProgress,
      )?;
      let tree = native.tree;
      let leaf_names: NodeMap<NodeSeqInput> = tree
        .graph
        .get_leaves()
        .map(|leaf| {
          (
            leaf.key(),
            NodeSeqInput {
              name: tree.names[leaf.key()].to_owned(),
              seq: None,
            },
          )
        })
        .collect();

      // Test codon-strided, irregular hypervariable-like, and boundary-crossing column subsets.
      let subsets: [Vec<usize>; 3] = [
        (0..len).step_by(3).collect(),
        (1..len).step_by(3).collect(),
        (0..len).filter(|c| c % 5 == 0 || c % 7 == 0).collect(),
      ];
      let schedule = GraphSchedule::new(&tree.graph)?;
      let root = schedule.preorder()[0];

      for subset in &subsets {
        if subset.is_empty() {
          continue;
        }
        let from_samples = fitch_partition(&native.samples, Some(subset), &tree.graph, &leaf_names, &NoopCancel)?;
        let inputs: NodeMap<NodeSeqInput> = tree
          .graph
          .get_leaves()
          .map(|leaf| -> Result<_, Report> {
            let name = tree.names[leaf.key()].to_owned();
            let sample = names
              .iter()
              .position(|other| *other == name)
              .ok_or_else(|| eyre::eyre!("Leaf '{name}' names no sample"))?;
            let sliced: Seq = subset.iter().map(|&col| seqs[sample][col]).collect();
            Ok((leaf.key(), NodeSeqInput { name, seq: Some(sliced) }))
          })
          .collect::<Result<_, _>>()?;
        let mut expected = create_fitch_partition(&tree.graph, alphabet.clone(), inputs, &NoopCancel)?;
        for (key, node) in &mut expected.nodes {
          if key != root {
            node.seq.sequence = seq![];
          }
        }
        assert_eq!(expected, from_samples);
        assert_eq!(marginal(&tree, expected)?, marginal(&tree, from_samples)?);
      }
      Ok(())
    }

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
