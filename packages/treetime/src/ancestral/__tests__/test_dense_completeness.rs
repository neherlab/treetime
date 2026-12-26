#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::partition::marginal::dense::partition::PartitionMarginalDense;
  use crate::partition::marginal::reconstruction::{DenseReconstruction, SparseReconstruction};
  use crate::seq::indel::InDel;
  use crate::test_utils::get_common_length;
  use crate::test_utils::leaf_seq_inputs;
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use treetime_graph::graph::Graph;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;

  fn setup_dense_with_unknowns() -> Result<(Graph, DenseReconstruction), Report> {
    let newick = "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;";
    let fasta = "
>A
ACGTNNACGT
>B
ACGTACNNGT
>C
ACGTACGTNN
>D
NNGTACGTAC
";
    let nwk_parsed = nwk_read(newick.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let graph: Graph = graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(fasta.as_bytes(), &alphabet)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();
    let length = get_common_length(&aln)?;

    let partition = PartitionMarginalDense::new(alphabet, &graph, &leaf_seq_inputs(&graph, &names, aln))?;
    let recon = DenseReconstruction::seeded(partition, jc69(JC69Params::default())?);
    let (recon, _) = recon.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    Ok((graph, recon))
  }

  fn setup_sparse_with_unknowns() -> Result<(Graph, SparseReconstruction), Report> {
    let newick = "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;";
    let fasta = "
>A
ACGTNNACGT
>B
ACGTACNNGT
>C
ACGTACGTNN
>D
NNGTACGTAC
";
    let nwk_parsed = nwk_read(newick.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let graph: Graph = graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(fasta.as_bytes(), &alphabet)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();
    let length = get_common_length(&aln)?;

    let fitch = create_fitch_partition(&graph, alphabet, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (partition, node_states) = fitch.into_marginal_sparse(&graph)?;
    let recon = SparseReconstruction::seeded(partition, jc69(JC69Params::default())?, node_states);
    let (recon, _) = recon.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    Ok((graph, recon))
  }

  #[test]
  fn test_dense_completeness_non_char_tracked_on_leaves() -> Result<(), Report> {
    let (_, recon) = setup_dense_with_unknowns()?;

    let leaf_a = recon
      .node_states
      .values()
      .find(|n| n.seq.ranges.unknown.contains(&(4, 6)));
    assert!(leaf_a.is_some(), "Leaf A should have unknown range (4,6)");

    let leaf_a = leaf_a.unwrap();
    assert!(
      !leaf_a.seq.ranges.non_char.is_empty(),
      "Leaf A should have non_char ranges"
    );
    assert!(
      leaf_a.seq.ranges.non_char.contains(&(4, 6)),
      "Leaf A non_char should contain (4,6)"
    );
    Ok(())
  }

  #[test]
  fn test_dense_completeness_effective_length_subtracts_unknowns() -> Result<(), Report> {
    let (graph, recon) = setup_dense_with_unknowns()?;

    let mut any_reduced = false;
    for edge in graph.get_edges() {
      let edge_key = edge.key();
      let eff_len = recon
        .partition
        .edge_effective_length(&recon.node_states, &graph, edge_key)?;
      assert!(
        eff_len <= 10,
        "Effective length {eff_len} should not exceed total length 10"
      );
      if eff_len < 10 {
        any_reduced = true;
      }
    }
    assert!(
      any_reduced,
      "At least one edge should have reduced effective length due to unknown positions"
    );
    Ok(())
  }

  #[test]
  fn test_dense_sparse_effective_length_agreement() -> Result<(), Report> {
    let (graph_d, recon_d) = setup_dense_with_unknowns()?;
    let (graph_s, recon_s) = setup_sparse_with_unknowns()?;

    let dense_edges = graph_d.get_edges().collect::<Vec<_>>();
    let sparse_edges = graph_s.get_edges().collect::<Vec<_>>();
    assert_eq!(dense_edges.len(), sparse_edges.len());

    for (de, se) in dense_edges.iter().zip(sparse_edges.iter()) {
      let dk = de.key();
      let sk = se.key();

      let dense_eff = recon_d
        .partition
        .edge_effective_length(&recon_d.node_states, &graph_d, dk)?;
      let sparse_eff = recon_s.partition.edge_effective_length(&graph_s, sk)?;

      assert_eq!(
        dense_eff, sparse_eff,
        "Edge effective length mismatch: dense={dense_eff}, sparse={sparse_eff} for edge {dk:?}/{sk:?}"
      );
    }

    Ok(())
  }

  fn setup_dense_with_gaps() -> Result<(Graph, DenseReconstruction), Report> {
    let newick = "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;";
    let fasta = "
>A
ACGT--ACGT
>B
ACGTACACGT
>C
AC--ACGTAC
>D
ACGTACGTAC
";
    let nwk_parsed = nwk_read(newick.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let graph: Graph = graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(fasta.as_bytes(), &alphabet)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();
    let length = get_common_length(&aln)?;

    let partition = PartitionMarginalDense::new(alphabet, &graph, &leaf_seq_inputs(&graph, &names, aln))?;
    let recon = DenseReconstruction::seeded(partition, jc69(JC69Params::default())?);
    let (recon, _) = recon.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    Ok((graph, recon))
  }

  #[test]
  fn test_dense_completeness_indels_populated() -> Result<(), Report> {
    let (_graph, recon) = setup_dense_with_gaps()?;

    let total_indels: usize = recon.edges.estimates.values().map(|e| e.indels.len()).sum();
    assert!(
      total_indels >= 2,
      "Expected at least 2 indels (one for A's gap, one for C's gap), got {total_indels}"
    );

    let has_deletion = recon
      .edges
      .estimates
      .values()
      .any(|e| e.indels.iter().any(InDel::is_deletion));
    assert!(
      has_deletion,
      "At least one deletion should be detected from gap-bearing leaves"
    );
    Ok(())
  }

  #[test]
  fn test_dense_completeness_edge_indel_count_nonzero() -> Result<(), Report> {
    let (graph, recon) = setup_dense_with_gaps()?;

    let total: usize = graph
      .get_edges()
      .map(|e| recon.partition.edge_indel_count(&recon.edges.estimates, e.key()))
      .sum();

    assert!(
      total >= 2,
      "edge_indel_count total should be at least 2 for gaps at (4,6) and (2,4), got {total}"
    );
    Ok(())
  }

  fn setup_sparse_with_gaps() -> Result<(Graph, SparseReconstruction), Report> {
    let newick = "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;";
    let fasta = "
>A
ACGT--ACGT
>B
ACGTACACGT
>C
AC--ACGTAC
>D
ACGTACGTAC
";
    let nwk_parsed = nwk_read(newick.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let graph: Graph = graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(fasta.as_bytes(), &alphabet)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();
    let length = get_common_length(&aln)?;

    let fitch = create_fitch_partition(&graph, alphabet, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (partition, node_states) = fitch.into_marginal_sparse(&graph)?;
    let recon = SparseReconstruction::seeded(partition, jc69(JC69Params::default())?, node_states);
    let (recon, _) = recon.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    Ok((graph, recon))
  }

  #[test]
  fn test_dense_sparse_indel_count_agreement() -> Result<(), Report> {
    let (graph_d, recon_d) = setup_dense_with_gaps()?;
    let (graph_s, recon_s) = setup_sparse_with_gaps()?;

    let dense_total: usize = graph_d
      .get_edges()
      .map(|e| recon_d.partition.edge_indel_count(&recon_d.edges.estimates, e.key()))
      .sum();

    let sparse_total: usize = graph_s
      .get_edges()
      .map(|e| recon_s.partition.edge_indel_count(e.key()))
      .sum();

    assert_eq!(
      dense_total, sparse_total,
      "Total indel count should agree between dense ({dense_total}) and sparse ({sparse_total})"
    );
    Ok(())
  }
}
