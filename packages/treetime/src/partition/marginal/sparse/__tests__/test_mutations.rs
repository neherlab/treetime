#[cfg(test)]
mod tests {
  use crate::partition::marginal::sparse::mutations::sparse_edge_mutations;
  use crate::seq::mutation::MutationTrack;
  use crate::test_utils::{make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use eyre::Report;
  use treetime_io::nwk::nwk_read;

  #[test]
  fn test_fixed_mode_change_is_reported_without_a_fitch_substitution() -> Result<(), Report> {
    let tree = "((A:3.0,B:0.2,C:0.2,D:0.2)X:0.3,E:0.2)root;";
    let alignment = ">A\nAAAA\n>B\nNAAA\n>C\nNAAA\n>D\nNAAA\n>E\nNAAA\n";
    let (_, part) = run_sparse_marginal_with_newick(tree, alignment, &make_nonuniform_gtr()?)?;
    let graph = nwk_read(tree.as_bytes())?.graph;
    assert_eq!(part.partition.root_sequence.as_str(), "AAAA");
    assert_eq!(
      part.partition.root_sequence(&part.node_states, &graph)?.as_str(),
      "TAAA"
    );
    let mutations = sparse_edge_mutations(
      &part.partition,
      &graph,
      part.leaf_downs(),
      false,
      false,
      &MutationTrack::Nucleotide,
    )?;
    assert_eq!(mutations.values().map(Vec::len).sum::<usize>(), 1);
    Ok(())
  }
}
