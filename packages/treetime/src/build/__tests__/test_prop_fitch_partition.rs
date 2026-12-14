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

    /// The partition from the samples and the built tree is the one the Fitch passes build from the alignment, without
    /// the sequences of the nodes other than the root, and the sparse marginal reconstruction from it has the same
    /// log-likelihood and imputed sequences
    #[test]
    fn test_prop_fitch_partition_of_samples_matches_alignment(seqs in gen_alignment_with_indels()) {
      helpers::check_partition(&seqs).unwrap();
    }
  }

  mod helpers {
    use crate::cancel::NoopCancel;
    use crate::partition::fitch::partition::PartitionFitch;
    use crate::partition::marginal::reconstruction::{MarginalReconstruction, SparseReconstruction};
    use crate::test_utils::{BuiltPartitions, TestDataset, built_partitions, make_nonuniform_gtr};
    use eyre::Report;
    use pretty_assertions::assert_eq;
    use treetime_graph::key_map::EdgeMap;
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
