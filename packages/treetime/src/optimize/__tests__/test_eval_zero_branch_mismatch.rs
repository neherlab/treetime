#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::optimize::dispatch::optimize_edge_lengths;
  use crate::optimize::gather::gather_edge_contributions;
  use crate::optimize::indel::IndelPolicy;
  use crate::optimize::params::BranchOptMethod;
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::set::PartitionSet;
  use crate::test_utils::leaf_seq_inputs;
  use eyre::Report;
  use indoc::indoc;
  use itertools::Itertools;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;

  #[test]
  fn test_eval_zero_branch_mismatch_newton_keeps_lengths_finite_and_non_negative() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.0,B:0.0)AB:0.0,(C:0.0,D:0.0)CD:0.0)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;

    let alphabet = Alphabet::default();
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
      &alphabet,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let fitch = create_fitch_partition(
      &graph,
      Alphabet::new(AlphabetName::Nuc)?,
      leaf_seq_inputs(&graph, &names, aln),
      &NoopCancel,
    )?;
    let (sparse_partition, sparse_node_states) = fitch.into_marginal_sparse(&graph)?;
    let reconstruction = PartitionSet::Sparse(vec![SparseReconstruction::seeded(
      sparse_partition,
      jc69(JC69Params::default())?,
      sparse_node_states,
    )]);
    let (reconstruction, _) =
      reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;

    let total_length = reconstruction.total_length();
    let contributions = gather_edge_contributions(&graph, &reconstruction)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;

    optimize_edge_lengths(
      &graph,
      total_length,
      &contributions,
      &indels,
      BranchOptMethod::Newton,
      &mut branch_lengths,
      &NoopCancel,
    )?;

    let invalid_lengths = graph
      .get_edges()
      .map(|edge_ref| (edge_ref.key(), branch_lengths[&edge_ref.key()]))
      .filter(|(_, branch_length)| branch_length.is_none_or(|bl| !bl.is_finite() || bl < 0.0))
      .collect_vec();
    assert!(
      invalid_lengths.is_empty(),
      "optimized branch lengths must be finite and non-negative, got {invalid_lengths:?}"
    );

    Ok(())
  }
}
