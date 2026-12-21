#[cfg(test)]
mod tests {
  use self::helpers::seq_with_changes;
  use crate::gtr::get_gtr::{F81Params, f81};
  use crate::partition::marginal::sparse::mutations::{differing_positions, sparse_edge_mutations};
  use crate::seq::mutation::MutationTrack;
  use crate::test_utils::{make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use eyre::Report;
  use itertools::Itertools;
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::sync::Arc;
  use treetime_io::nwk::nwk_read;

  #[rustfmt::skip]
  #[rstest]
  #[case::empty(              0, vec![])]
  #[case::identical(        130, vec![])]
  #[case::single_block(      20, vec![0, 7, 19])]
  #[case::block_edges(      130, vec![0, 63, 64, 127, 128, 129])]
  #[case::exact_blocks(     128, vec![62, 63, 64, 65, 127])]
  #[case::every_position(    70, (0..70).collect_vec())]
  #[trace]
  fn test_mutations_differing_positions(#[case] len: usize, #[case] changes: Vec<usize>) {
    let parent = Arc::new(seq_with_changes(len, &[]));
    let child = Arc::new(seq_with_changes(len, &changes));

    let actual = differing_positions(&parent, &child).collect_vec();

    assert_eq!(changes, actual);
  }

  #[test]
  fn test_default_fixed_mode_is_reported_without_a_fitch_substitution() -> Result<(), Report> {
    let tree = "(x:2,y:2,z:20)R;";
    let alignment = ">x\nC\n>y\nC\n>z\nT\n";
    let model = f81(F81Params {
      pi: Some(array![0.7, 0.1, 0.1, 0.1]),
      ..F81Params::default()
    })?;
    let (_, part) = run_sparse_marginal_with_newick(tree, alignment, &model)?;
    let graph = nwk_read(tree.as_bytes())?.graph;
    assert_eq!(part.partition.root_sequence.as_str(), "C");
    assert_eq!(
      part.partition.root_sequence(&part.node_states, &graph)?.as_str(),
      "A"
    );
    let mutations = sparse_edge_mutations(
      &part.partition,
      &graph,
      &part.node_states,
      part.leaf_downs(),
      false,
      false,
      &MutationTrack::Nucleotide,
    )?;
    assert_eq!(mutations.values().map(Vec::len).sum::<usize>(), 3);
    Ok(())
  }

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
      &part.node_states,
      part.leaf_downs(),
      false,
      false,
      &MutationTrack::Nucleotide,
    )?;
    assert_eq!(mutations.values().map(Vec::len).sum::<usize>(), 1);
    Ok(())
  }

  mod helpers {
    use treetime_primitives::Seq;

    pub(crate) fn seq_with_changes(len: usize, changes: &[usize]) -> Seq {
      let text: String = (0..len)
        .map(|pos| if changes.contains(&pos) { 'C' } else { 'A' })
        .collect();
      Seq::try_from_str(&text).expect("an ACGT text is a valid sequence")
    }
  }
}
