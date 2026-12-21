#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{GtrModel, JC69Params};
  use crate::partition::create::{Representation, build_marginal_partition};
  use crate::partition::history::History;
  use crate::partition::rate_rule::RateRule;
  use crate::partition::set::PartitionSet;
  use crate::progress::NoopProgress;
  use crate::seq::overlay::SeqOverlay;
  use crate::test_utils::jc69_input_branch_model;
  use crate::test_utils::{leaf_seq_inputs, make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use crate::timetree::branch_model::BranchModel;
  use crate::timetree::convergence::sequence_changes::{
    AncestralStateSnapshot, capture_ancestral_states, count_sequence_changes,
  };
  use eyre::Report;
  use indoc::indoc;
  use itertools::Itertools;
  use treetime_graph::key_map::NodeMap;
  use treetime_graph::keymap;
  use treetime_graph::schedule::GraphSchedule;

  use pretty_assertions::assert_eq;
  use std::collections::BTreeSet;
  use treetime_graph::graph::Graph;
  use treetime_graph::node::GraphNodeKey;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{AlignmentRecord, Seq};

  const TREE: &str = "((A:0.1,B:0.1)AB:0.1,(C:0.1,D:0.1)CD:0.1)root;";

  #[test]
  fn test_count_sequence_changes_counts_differing_and_extra_positions_of_shared_nodes() -> Result<(), Report> {
    let mut graph = Graph::new();
    let [n0, n1, n2, n3] = [(); 4].map(|()| graph.add_node());
    let previous: AncestralStateSnapshot = keymap! {
      n0 => SeqOverlay::from(Seq::try_from_str("ACGT")?),
      n1 => SeqOverlay::from(Seq::try_from_str("AAAA")?),
      n2 => SeqOverlay::from(Seq::try_from_str("CC")?),
    };
    let current: AncestralStateSnapshot = keymap! {
      n0 => SeqOverlay::from(Seq::try_from_str("TCGA")?),
      n1 => SeqOverlay::from(Seq::try_from_str("AAAAAA")?),
      n3 => SeqOverlay::from(Seq::try_from_str("GG")?),
    };

    assert_eq!(4, count_sequence_changes(&[previous], &[current]));
    Ok(())
  }

  #[test]
  fn test_count_sequence_changes_of_equal_snapshots_is_zero() -> Result<(), Report> {
    let mut graph = Graph::new();
    let [n0] = [(); 1].map(|()| graph.add_node());
    let previous: AncestralStateSnapshot = keymap! { n0 => SeqOverlay::from(Seq::try_from_str("ACGT")?) };
    let current: AncestralStateSnapshot = keymap! { n0 => SeqOverlay::from(Seq::try_from_str("ACGT")?) };

    assert_eq!(0, count_sequence_changes(&[previous], &[current]));
    Ok(())
  }

  #[test]
  fn test_count_sequence_changes_sums_over_partitions() -> Result<(), Report> {
    let mut graph = Graph::new();
    let [n0] = [(); 1].map(|()| graph.add_node());
    let previous: Vec<AncestralStateSnapshot> = vec![
      keymap! { n0 => SeqOverlay::from(Seq::try_from_str("ACGT")?) },
      keymap! { n0 => SeqOverlay::from(Seq::try_from_str("AAA")?) },
    ];
    let current: Vec<AncestralStateSnapshot> = vec![
      keymap! { n0 => SeqOverlay::from(Seq::try_from_str("TCGT")?) },
      keymap! { n0 => SeqOverlay::from(Seq::try_from_str("ACC")?) },
    ];

    assert_eq!(3, count_sequence_changes(&previous, &current));
    Ok(())
  }

  #[test]
  fn test_capture_ancestral_states_without_reconstruction_is_empty() -> Result<(), Report> {
    let graph = nwk_read(TREE.as_bytes())?.graph;

    assert_eq!(
      0,
      capture_ancestral_states(&graph, &jc69_input_branch_model(1000))?.len()
    );
    Ok(())
  }

  #[test]
  fn test_capture_ancestral_states_gives_every_internal_node_a_full_length_sequence() -> Result<(), Report> {
    let (graph, branch_model) = helpers::sparse_model(indoc! {"
      >A
      ACGTACGTAC
      >B
      ACGTACGTAA
      >C
      TCGTACGAAC
      >D
      TCGTACGAAC
    "})?;

    let actual = helpers::single_partition(capture_ancestral_states(&graph, &branch_model)?);

    let internal: BTreeSet<GraphNodeKey> = graph
      .get_nodes()
      .filter(|node| !node.is_leaf())
      .map(|node| node.key())
      .collect();
    assert_eq!(internal, actual.keys().collect::<BTreeSet<_>>());
    let lengths: NodeMap<usize> = actual.iter().map(|(key, seq)| (key, seq.to_seq().len())).collect();
    let expected_lengths: NodeMap<usize> = internal.iter().map(|key| (*key, 10)).collect();
    assert_eq!(expected_lengths, lengths);
    Ok(())
  }

  #[test]
  fn test_capture_ancestral_states_of_identical_leaves_is_the_shared_sequence() -> Result<(), Report> {
    let (graph, branch_model) = helpers::sparse_model(indoc! {"
      >A
      ACGTACGTAC
      >B
      ACGTACGTAC
      >C
      ACGTACGTAC
      >D
      ACGTACGTAC
    "})?;

    let actual = helpers::single_partition(capture_ancestral_states(&graph, &branch_model)?);

    let shared = Seq::try_from_str("ACGTACGTAC")?;
    let expected: NodeMap<Seq> = graph
      .get_nodes()
      .filter(|node| !node.is_leaf())
      .map(|node| (node.key(), shared.clone()))
      .collect();
    assert_eq!(expected, helpers::materialize(&actual));
    Ok(())
  }

  #[test]
  fn test_capture_ancestral_states_of_sparse_partition_is_the_emitted_history() -> Result<(), Report> {
    let tree = "(((A:0.01,B:0.01)X:10,C:0.001)Y:0.001,D:0.001)R;";
    let data = ">A\nNNR-N\n>B\nNNGNN\n>C\nACGAN\n>D\nACGAN\n";
    let graph = nwk_read(tree.as_bytes())?.graph;
    let schedule = GraphSchedule::new(&graph)?;
    let (_, sparse) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
    let expected: NodeMap<Seq> = graph
      .get_internal_nodes()
      .map(|node| {
        Ok((
          node.key(),
          History::Marginal(&sparse).sequence(&schedule, node.key(), true)?,
        ))
      })
      .collect::<Result<_, Report>>()?;

    let branch_model = BranchModel::Marginal(PartitionSet::Sparse(vec![sparse]));
    let actual = helpers::single_partition(capture_ancestral_states(&graph, &branch_model)?);

    assert_eq!(expected, helpers::materialize(&actual));
    Ok(())
  }

  mod helpers {
    use super::*;
    use treetime_graph::key_map::NodeMap;

    pub(super) fn single_partition(snapshots: Vec<AncestralStateSnapshot>) -> AncestralStateSnapshot {
      snapshots.into_iter().exactly_one().expect("one partition")
    }

    pub(super) fn materialize(snapshot: &AncestralStateSnapshot) -> NodeMap<Seq> {
      snapshot.iter().map(|(key, seq)| (key, seq.to_seq())).collect()
    }

    pub(super) fn sparse_model(fasta: &str) -> Result<(Graph, BranchModel), Report> {
      let nwk_parsed = nwk_read(TREE.as_bytes())?;
      let names = nwk_parsed.names.clone();
      let graph = nwk_parsed.graph;
      let branch_lengths = branch_lengths_or_zero(&nwk_parsed.branch_lengths);
      let alphabet = Alphabet::new(AlphabetName::Nuc)?;
      let aln: Vec<AlignmentRecord> = fasta_read(fasta.as_bytes(), &alphabet)?
        .into_iter()
        .map(AlignmentRecord::from)
        .collect();
      let reconstruction = PartitionSet::from(build_marginal_partition(
        Representation::Sparse,
        &GtrModel::JC69(JC69Params::default()),
        RateRule::Unit,
        &graph,
        alphabet,
        leaf_seq_inputs(&graph, &names, aln),
        &branch_lengths,
        &NoopCancel,
        &NoopProgress,
      )?);
      let (reconstruction, _) = reconstruction.marginal_update(&graph, &branch_lengths, &NoopCancel)?;
      Ok((graph, BranchModel::Marginal(reconstruction)))
    }
  }
}
