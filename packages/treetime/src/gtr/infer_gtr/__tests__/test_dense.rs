#![allow(
  clippy::integer_division,
  reason = "test and benchmark code: index and expected-value casts, and scratch collections"
)]

#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::infer_gtr::common::{
    InferGtrOptions, accumulate_mutation_counts, get_branch_mutation_matrix, infer_gtr_from_counts,
  };
  use crate::partition::marginal::dense::partition::PartitionMarginalDense;
  use crate::partition::marginal::reconstruction::DenseReconstruction;
  use crate::partition::marginal::shared::update::TransitionCounts;
  use crate::pretty_assert_ulps_eq;
  use crate::progress::NoopProgress;
  use crate::test_utils::leaf_seq_inputs;
  use eyre::Report;
  use indoc::indoc;
  use ndarray::{Array1, Array2, array};
  use pretty_assertions::assert_eq;
  use treetime_graph::key_map::EdgeMap;

  use std::sync::LazyLock;

  use treetime_graph::graph::Graph;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::{
    pretty_assert_abs_diff_eq, pretty_assert_array_nonneg, pretty_assert_array_offdiag_upper_bounded,
    pretty_assert_array_positive,
  };

  static NUC_ALPHABET: LazyLock<Alphabet> = LazyLock::new(Alphabet::default);

  fn setup_dense_partition(
    tree_nwk: &str,
    aln: &[AlignmentRecord],
  ) -> Result<(Graph, DenseReconstruction, EdgeMap<Option<f64>>), Report> {
    let nwk_parsed = nwk_read(tree_nwk.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let graph: Graph = graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params {
      alphabet: AlphabetName::Nuc,
      ..JC69Params::default()
    })?;

    let partition = PartitionMarginalDense::new(alphabet, &graph, &leaf_seq_inputs(&graph, &names, aln.to_vec()))?;
    let recon = DenseReconstruction::seeded(partition, gtr);
    let (recon, _) = recon.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    Ok((graph, recon, branch_lengths))
  }

  #[test]
  fn test_uniform_sequences() -> Result<(), Report> {
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {br#"
      >A
      ACGT
      >B
      ACGT
      >C
      ACGT
      >D
      ACGT
      "#}
      .as_slice(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let (graph, recon, branch_lengths) =
      setup_dense_partition("((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;", &aln)?;

    let counts = recon.partition.count_transitions(
      recon.model.gtr(),
      &graph,
      &branch_lengths_or_zero(&branch_lengths),
      &recon.node_states,
      &recon.edges.backward,
      &recon.edges.forward,
    )?;

    pretty_assert_array_nonneg!(counts.nij);
    pretty_assert_array_offdiag_upper_bounded!(counts.nij, bound = 0.1);

    assert_eq!(array![1.0, 1.0, 1.0, 1.0], counts.root_state);

    Ok(())
  }

  #[test]
  fn test_single_mutation() -> Result<(), Report> {
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {br#"
      >A
      ACGT
      >B
      CCGT
      "#}
      .as_slice(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let (graph, recon, branch_lengths) = setup_dense_partition("(A:0.1,B:0.1)root:0.0;", &aln)?;

    let counts = recon.partition.count_transitions(
      recon.model.gtr(),
      &graph,
      &branch_lengths_or_zero(&branch_lengths),
      &recon.node_states,
      &recon.edges.backward,
      &recon.edges.forward,
    )?;

    let total_mutations: f64 = counts
      .nij
      .iter()
      .enumerate()
      .filter_map(|(idx, &val)| {
        let i = idx / 4;
        let j = idx % 4;
        (i != j).then_some(val)
      })
      .sum();

    assert!(
      total_mutations >= 1.0,
      "Expected at least 1 mutation, got {total_mutations}"
    );

    Ok(())
  }

  #[test]
  fn test_zero_branch_lengths() -> Result<(), Report> {
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {br#"
      >A
      ACGT
      >B
      CCGT
      >C
      ACGT
      >D
      CCGT
      "#}
      .as_slice(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let (graph, recon, branch_lengths) =
      setup_dense_partition("((A:0.0,B:0.0)AB:0.0,(C:0.0,D:0.0)CD:0.0)root:0.0;", &aln)?;

    let counts = recon.partition.count_transitions(
      recon.model.gtr(),
      &graph,
      &branch_lengths_or_zero(&branch_lengths),
      &recon.node_states,
      &recon.edges.backward,
      &recon.edges.forward,
    )?;

    let ti_max = counts.Ti.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(ti_max < 1e-2, "max(Ti) = {ti_max} should be < 1e-2 for clamped zero-BL");

    let total_off_diagonal: f64 = counts
      .nij
      .indexed_iter()
      .filter(|&((i, j), _)| i != j)
      .map(|(_, &v)| v)
      .sum();
    assert!(
      total_off_diagonal < 5.0,
      "total off-diagonal nij = {total_off_diagonal} should be < 5.0 for clamped zero-BL"
    );

    assert!(counts.root_state.sum() > 0.0, "root_state should be populated");

    Ok(())
  }

  #[test]
  fn test_zero_branch_lengths_unclamped() -> Result<(), Report> {
    let n_states = 4;

    let exp_qt = Array2::eye(n_states);

    let messages = Array2::eye(n_states);

    let mut_stack = get_branch_mutation_matrix(&messages, &messages, &exp_qt);

    let mut nij = Array2::zeros((n_states, n_states));
    let mut ti = Array1::zeros(n_states);

    accumulate_mutation_counts(&mut_stack, 0.0, &mut nij, &mut ti);

    let expected_ti: Array1<f64> = Array1::zeros(n_states);
    assert_eq!(expected_ti, ti);

    let expected_nij: Array2<f64> = Array2::eye(n_states);
    assert_eq!(expected_nij, nij);

    Ok(())
  }

  #[test]
  fn test_produces_valid_model() -> Result<(), Report> {
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {br#"
      >A
      ACATCGCCGTAGAC
      >B
      GCATCCCTGTAGGG
      >C
      CCGGCGATGTGTTG
      >D
      TCGGCCGTGTGTTG
      "#}
      .as_slice(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let tree_nwk = "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;";
    let (graph, recon, branch_lengths) = setup_dense_partition(tree_nwk, &aln)?;

    let counts = recon.partition.count_transitions(
      recon.model.gtr(),
      &graph,
      &branch_lengths_or_zero(&branch_lengths),
      &recon.node_states,
      &recon.edges.backward,
      &recon.edges.forward,
    )?;
    let result = infer_gtr_from_counts(&counts, &InferGtrOptions::default(), &NoopProgress)?;

    pretty_assert_abs_diff_eq!(result.W, result.W.t().to_owned(), epsilon = 1e-9);
    pretty_assert_ulps_eq!(1.0, result.pi.sum(), epsilon = 1e-9);
    pretty_assert_array_positive!(result.pi);

    assert!(
      result.mu.value() > 0.0,
      "mu should be positive, got {}",
      result.mu.value()
    );

    Ok(())
  }
}
