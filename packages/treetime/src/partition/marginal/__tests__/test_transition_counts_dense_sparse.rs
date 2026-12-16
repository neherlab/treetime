#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::shared::data::count_transitions_dense;
  use crate::partition::marginal::shared::update::TransitionCounts;
  use crate::test_utils::{
    arb_simulated_case, expand_sparse_edges, expand_sparse_roots, expanded_dense_inputs, gtr_from_model,
    run_dense_marginal_with_newick, run_sparse_marginal, run_sparse_marginal_with_newick,
  };
  use eyre::Report;
  use indoc::indoc;
  use proptest::prelude::{ProptestConfig, proptest};
  use treetime_graph::key_map::EdgeMap;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_simulation::branch_lengths::exact;
  use treetime_utils::{pretty_assert_abs_diff_eq, pretty_assert_relative_eq};

  #[test]
  fn test_transition_counts_dense_sparse_agree_with_gaps_missing_column_and_ambiguity() -> Result<(), Report> {
    let newick = "((A:0.21,B:0.32)AB:0.18,(C:0.27,(D:0.19,E:0.24)DE:0.15)CDE:0.22)root:0.01;";
    let alignment = indoc! {"
      >A
      ACGTANCGTA-GTCA
      >B
      AGGTCNCG-AAGTTA
      >C
      TCGAANCGTRCGACA
      >D
      ACCTGNC--AAGTCG
      >E
      ACGTTNCGTAA-TCA
    "};
    let gtr = jc69(JC69Params::default())?;
    let (_, dense) = run_dense_marginal_with_newick(newick, alignment, &gtr)?;
    let (_, sparse) = run_sparse_marginal_with_newick(newick, alignment, &gtr)?;
    let NwkParse {
      graph, branch_lengths, ..
    } = nwk_read(newick.as_bytes())?;
    let branch_lengths = branch_lengths_or_zero(&branch_lengths);

    let expected = dense.partition.count_transitions(
      &dense.gtr,
      &graph,
      &branch_lengths,
      &dense.node_states,
      &dense.edges.backward,
      &dense.edges.forward,
    )?;
    let actual = sparse.partition.count_transitions(
      &sparse.gtr,
      &graph,
      &branch_lengths,
      &sparse.node_states,
      &sparse.edges.backward,
      &sparse.edges.forward,
    )?;

    pretty_assert_abs_diff_eq!(expected.nij, actual.nij, epsilon = 1e-10);
    pretty_assert_abs_diff_eq!(expected.Ti, actual.Ti, epsilon = 1e-10);
    pretty_assert_abs_diff_eq!(expected.root_state, actual.root_state, epsilon = 1e-10);
    Ok(())
  }

  #[test]
  fn test_observation_coverage_is_independent_of_the_posterior() -> Result<(), Report> {
    let newick = "((A:0.2,B:0.2,C:0.2,D:0.2)X:0.3,E:0.2)root;";
    // The first site has a uniform conditional likelihood despite four observations.
    // The second case has a nonuniform prior but no observations in column two.
    for (alignment, gtr, dwell, root_sites) in [
      (
        ">A\nAAAA\n>B\nCAAA\n>C\nGAAA\n>D\nTAAA\n>E\nAAAA\n",
        jc69(JC69Params::default())?,
        5.2,
        4.0,
      ),
      (
        ">A\nANAA\n>B\nANAA\n>C\nANAA\n>D\nANAA\n>E\nANAA\n",
        crate::test_utils::make_nonuniform_gtr()?,
        3.9,
        3.0,
      ),
    ] {
      let (_, dense) = run_dense_marginal_with_newick(newick, alignment, &gtr)?;
      let (_, sparse) = run_sparse_marginal_with_newick(newick, alignment, &gtr)?;
      let NwkParse {
        graph, branch_lengths, ..
      } = nwk_read(newick.as_bytes())?;
      let branch_lengths = branch_lengths_or_zero(&branch_lengths);

      let expected = dense.partition.count_transitions(
        &dense.gtr,
        &graph,
        &branch_lengths,
        &dense.node_states,
        &dense.edges.backward,
        &dense.edges.forward,
      )?;
      let actual = sparse.partition.count_transitions(
        &sparse.gtr,
        &graph,
        &branch_lengths,
        &sparse.node_states,
        &sparse.edges.backward,
        &sparse.edges.forward,
      )?;

      pretty_assert_abs_diff_eq!(expected.nij, actual.nij, epsilon = 1e-10);
      pretty_assert_abs_diff_eq!(expected.Ti, actual.Ti, epsilon = 1e-10);
      pretty_assert_abs_diff_eq!(expected.root_state, actual.root_state, epsilon = 1e-10);
      pretty_assert_abs_diff_eq!(dwell, actual.Ti.sum(), epsilon = 1e-10);
      pretty_assert_abs_diff_eq!(root_sites, actual.root_state.sum(), epsilon = 1e-10);
    }
    Ok(())
  }

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn test_prop_transition_counts_sparse_matches_dense_on_expanded_messages(spec in arb_simulated_case()) {
      let case = spec.simulate().expect("a case of the strategy simulates");
      let graph = &case.tree.graph;
      let lengths: EdgeMap<Option<f64>> = exact(&case.tree.edge_durations(), &case.model)
        .expect("branch lengths of the simulated tree")
        .into_iter()
        .map(|(edge, length)| (edge, Some(length)))
        .collect();
      let branch_lengths: EdgeMap<f64> = lengths.iter().map(|(edge, length)| (edge, length.unwrap_or(0.0))).collect();
      let records = case.sequences.leaf_records(graph, &case.tree.names);
      let gtr = gtr_from_model(&case.model, 1.0).expect("the model of the case builds a GTR");
      let (_, sparse) = run_sparse_marginal(graph, &lengths, &case.tree.names, &records, gtr.clone())
        .expect("the sparse reconstruction runs");

      let actual = sparse
        .partition
        .count_transitions(&gtr, graph, &branch_lengths, &sparse.node_states, &sparse.edges.backward, &sparse.edges.forward)
        .expect("the sparse counter runs");
      let edges = expand_sparse_edges(&sparse.partition, graph, &sparse.node_states, &sparse.edges.backward, &sparse.edges.forward)
        .expect("the sparse messages expand");
      let roots = expand_sparse_roots(&sparse.partition, graph, &sparse.node_states).expect("the root profile expands");
      let expected = count_transitions_dense(
        &expanded_dense_inputs(&sparse.partition),
        &gtr,
        graph,
        &branch_lengths,
        &roots,
        &edges.backward,
        &edges.forward,
      )
      .expect("the dense counter runs");

      pretty_assert_relative_eq!(expected.nij, actual.nij, max_relative = 1e-12);
      pretty_assert_relative_eq!(expected.Ti, actual.Ti, max_relative = 1e-12);
      pretty_assert_relative_eq!(expected.root_state, actual.root_state, max_relative = 1e-12);
    }
  }
}
