#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
  use crate::partition::marginal::sparse::reroot::reroot_sparse;
  use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeObs, SparseNodeState};
  use crate::progress::NoopProgress;
  use crate::reroot::date_free::{LengthsAdvice, reroot_date_free};
  use crate::reroot::params::RerootSpec;
  use crate::seq::mutation::Sub;
  use crate::test_utils::{
    deletion, find_edge_key, find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick,
    sparse_edge_obs,
  };
  use eyre::Report;
  use helpers::c;
  use itertools::Itertools;
  use rstest::rstest;
  use treetime_graph::keymap;
  use treetime_graph::scope::Inheritance;
  use treetime_utils::pretty_assert_abs_diff_eq;

  use pretty_assertions::assert_eq;
  use treetime_graph::reroot::{RerootResult, remove_stem_root};
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::Seq;

  #[test]
  fn test_sparse_reroot_stem_removal_gives_the_root_the_stem_child_sequence() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)R:0.001)STEM;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).expect("named node exists");
    let (stem_key, r_key, a_key, b_key) = (key("STEM"), key("R"), key("A"), key("B"));
    let edge = |source: &str, target: &str| find_edge_key(&graph, &names, source, target).expect("edge exists");
    let (stem_edge, r_a_edge, r_b_edge) = (edge("STEM", "R"), edge("R", "A"), edge("R", "B"));
    let stem_seq = Seq::try_from_slice(b"ACGTACGT")?;
    let r_seq = Seq::try_from_slice(b"ACTTA--T")?;
    let partition = PartitionMarginalSparse {
      alphabet: alphabet.clone(),
      length: 8,
      total_length: 8,
      root_sequence: stem_seq.clone(),
      obs_nodes: keymap! {
        stem_key => SparseNodeObs::new(&stem_seq, &alphabet),
        r_key => SparseNodeObs::new(&r_seq, &alphabet),
        a_key => SparseNodeObs::new(&r_seq, &alphabet),
        b_key => SparseNodeObs::new(&r_seq, &alphabet),
      },
      obs_edges: keymap! {
        stem_edge => sparse_edge_obs(
          vec![Sub::new(c(b'G'), 2_usize, c(b'T'))?],
          vec![deletion((5, 7), Seq::try_from_slice(b"CG")?)],
        ),
        r_a_edge => SparseEdgeObs::default(),
        r_b_edge => SparseEdgeObs::default(),
      },
      impute_missing_data: false,
      inheritance: Inheritance::ALL,
    };
    let node_states = keymap! {
      stem_key => SparseNodeState::leaf(&stem_seq),
      r_key => SparseNodeState::leaf(&r_seq),
      a_key => SparseNodeState::leaf(&r_seq),
      b_key => SparseNodeState::leaf(&r_seq),
    };
    let stem = remove_stem_root(&mut graph, stem_key)?.expect("STEM has one child");
    let changes = RerootResult {
      stem_removal: Some(stem),
      ..RerootResult::unchanged(r_key)
    };

    let recon = reroot_sparse(
      vec![SparseReconstruction::seeded(
        partition,
        jc69(JC69Params::default())?,
        node_states,
      )],
      &graph,
      &changes,
    )?
    .remove(0);

    assert_eq!(r_seq, recon.partition.root_sequence);
    assert_eq!(
      vec![r_key, a_key, b_key].into_iter().sorted().collect_vec(),
      recon.partition.obs_nodes.keys().collect_vec()
    );
    assert_eq!(
      vec![r_a_edge, r_b_edge].into_iter().sorted().collect_vec(),
      recon.partition.obs_edges.keys().collect_vec()
    );
    assert_eq!(
      vec![r_key, a_key, b_key].into_iter().sorted().collect_vec(),
      recon.node_states.keys().collect_vec()
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::into_a_clade_without_data("((A:0.1,B:0.1)X:0.1,C:0.1)R;", ">A\nN\n>B\nN\n>C\nA\n")]
  #[case::observed_below_gaps("(A:0.2,((B:0.01,C:0.01)Y:0.01,D:0.01)Z:0.01,E:0.01)R;", ">A\nAAA\n>B\nAGA\n>C\nA-A\n>D\nA-A\n>E\nA-A\n")]
  #[case::away_from_a_gapped_root(  "(A:0.1,B:0.1,C:0.1)R;",         ">A\nAAA\n>B\nA-A\n>C\nA-A\n")]
  #[trace]
  fn test_sparse_reroot_keeps_log_lh(#[case] tree: &str, #[case] data: &str) -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let (expected, reconstruction) = run_sparse_marginal_with_newick(tree, data, &model)?;
    let mut parsed = nwk_read(tree.as_bytes())?;
    let key = find_node_key_by_name(&parsed.graph, &parsed.names, "A").expect("named node exists");
    let changes = reroot_date_free(
      &mut parsed.graph,
      &mut parsed.branch_lengths,
      &RerootSpec::Tips(vec![key]),
      &|_| false,
      LengthsAdvice::InitialBranchLengths,
      &mut parsed.names,
      &NoopProgress,
    )?;
    let rerooted = reroot_sparse(vec![reconstruction], &parsed.graph, &changes)?.remove(0);
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let (_, actual) = rerooted.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    pretty_assert_abs_diff_eq!(expected, actual.value(), epsilon = 1e-12);
    Ok(())
  }

  mod helpers {
    use treetime_primitives::AsciiChar;

    pub(super) fn c(byte: u8) -> AsciiChar {
      AsciiChar::from_byte_unchecked(byte)
    }
  }
}
