#[cfg(test)]
mod tests {
  use super::super::test_dense_sparse_equivalence_support::tests::{
    NUC_ALPHABET, TREE_NEWICK, setup_dense_only, setup_sparse_only,
  };
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::pretty_assert_ulps_eq;
  use eyre::Report;
  use indoc::indoc;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;

  #[test]
  fn test_dense_sparse_initial_log_lh_equivalence() -> Result<(), Report> {
    let aln = super::super::test_dense_sparse_equivalence_support::tests::gap_free_alignment()?;

    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_dense_names = nwk_parsed.names.clone();
    let graph_dense = nwk_parsed.graph;
    let branch_lengths_dense = nwk_parsed.branch_lengths;
    let dense_reconstruction = setup_dense_only(&graph_dense, &graph_dense_names, &aln, &branch_lengths_dense)?;
    let (dense_reconstruction, log_lh_dense) = dense_reconstruction.marginal_update(
      &graph_dense,
      &branch_lengths_or_zero(&branch_lengths_dense),
      &NoopCancel,
    )?;
    let log_lh_dense = log_lh_dense.value();

    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_sparse_names = nwk_parsed.names.clone();
    let graph_sparse = nwk_parsed.graph;
    let branch_lengths_sparse = nwk_parsed.branch_lengths;
    let sparse_reconstruction = setup_sparse_only(&graph_sparse, &graph_sparse_names, &aln, &branch_lengths_sparse)?;
    let (sparse_reconstruction, log_lh_sparse) = sparse_reconstruction.marginal_update(
      &graph_sparse,
      &branch_lengths_or_zero(&branch_lengths_sparse),
      &NoopCancel,
    )?;
    let log_lh_sparse = log_lh_sparse.value();

    pretty_assert_ulps_eq!(log_lh_dense, log_lh_sparse, max_ulps = 100);

    Ok(())
  }

  #[test]
  fn test_dense_sparse_initial_log_lh_equivalence_with_mutations() -> Result<(), Report> {
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
      >A
      AAAAAAAAAAAAAAAA
      >B
      CCCCCCCCCCCCCCCC
      >C
      GGGGGGGGGGGGGGGG
      >D
      TTTTTTTTTTTTTTTT
    "#}
      .as_bytes(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_dense_names = nwk_parsed.names.clone();
    let graph_dense = nwk_parsed.graph;
    let branch_lengths_dense = nwk_parsed.branch_lengths;
    let dense_reconstruction = setup_dense_only(&graph_dense, &graph_dense_names, &aln, &branch_lengths_dense)?;
    let (dense_reconstruction, log_lh_dense) = dense_reconstruction.marginal_update(
      &graph_dense,
      &branch_lengths_or_zero(&branch_lengths_dense),
      &NoopCancel,
    )?;
    let log_lh_dense = log_lh_dense.value();

    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_sparse_names = nwk_parsed.names.clone();
    let graph_sparse = nwk_parsed.graph;
    let branch_lengths_sparse = nwk_parsed.branch_lengths;
    let sparse_reconstruction = setup_sparse_only(&graph_sparse, &graph_sparse_names, &aln, &branch_lengths_sparse)?;
    let (sparse_reconstruction, log_lh_sparse) = sparse_reconstruction.marginal_update(
      &graph_sparse,
      &branch_lengths_or_zero(&branch_lengths_sparse),
      &NoopCancel,
    )?;
    let log_lh_sparse = log_lh_sparse.value();

    pretty_assert_ulps_eq!(log_lh_dense, log_lh_sparse, max_ulps = 100);

    Ok(())
  }
}
