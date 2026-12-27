use crate::branch_lengths::branch_lengths_or_zero;
use crate::gtr::gtr::GTR;
use crate::partition::marginal::shared::update::TransitionCounts;
use crate::partition::marginal::sparse::edge_profiles::visit_edge_profiles;
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::test_utils::{make_nonuniform_gtr, run_dense_marginal_with_newick, run_sparse_marginal_with_newick};
use eyre::Report;
use treetime_io::nwk::nwk_read;
use treetime_utils::pretty_assert_abs_diff_eq;

#[test]
fn independent_tip_insertion_contributes_one_equilibrium_factor() -> Result<(), Report> {
  let gtr = make_nonuniform_gtr()?;
  let alignment = ">A\n-\n>B\n-\n>C\nA\n>D\nG\n";
  let expected = (gtr.pi()[0] * gtr.pi()[2]).ln();
  for length in [0.1, 0.5] {
    let tree = format!("((A:0.3,(B:0.25,C:{length})BC:0.2)ABC:0.25,D:0.4)root;");
    let (dense_lh, dense) = run_dense_marginal_with_newick(&tree, alignment, &gtr)?;
    let (sparse_lh, sparse) = run_sparse_marginal_with_newick(&tree, alignment, &gtr)?;
    pretty_assert_abs_diff_eq!(expected, dense_lh, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(expected, sparse_lh, epsilon = 1e-12);
    let parsed = nwk_read(tree.as_bytes())?;
    let graph = &parsed.graph;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let dense_counts = dense.partition.count_transitions(
      &gtr,
      graph,
      &lengths,
      &dense.node_states,
      &dense.edges.backward,
      &dense.edges.forward,
    )?;
    let sparse_counts = sparse.partition.count_transitions(
      &gtr,
      graph,
      &lengths,
      &sparse.node_states,
      &sparse.edges.backward,
      &sparse.edges.forward,
    )?;
    pretty_assert_abs_diff_eq!(dense_counts.nij, sparse_counts.nij, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(dense_counts.Ti, sparse_counts.Ti, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(dense_counts.root_state, sparse_counts.root_state, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(2.0, sparse_counts.root_state.sum(), epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(0.4, sparse_counts.Ti.sum(), epsilon = 1e-12);
    for edge in graph.get_edges() {
      let key = edge.key();
      let covered = visit_edge_profiles(&sparse.edges.backward[&key], &sparse.edges.forward[&key], |_| {})?;
      let expected_sites = usize::from(parsed.names[edge.target()] == *"D");
      assert_eq!(expected_sites, covered);
      assert_eq!(
        expected_sites,
        dense.partition.edge_effective_length(&dense.node_states, graph, key)?
      );
      assert_eq!(expected_sites, sparse.partition.edge_effective_length(graph, key)?);
      pretty_assert_abs_diff_eq!(
        expected,
        dense.node_states[&edge.target()].profile.log_lh.value(),
        epsilon = 1e-12
      );
      pretty_assert_abs_diff_eq!(
        expected,
        sparse.node_states[&edge.target()].profile.log_lh.value(),
        epsilon = 1e-12
      );
    }
  }
  Ok(())
}

#[test]
fn internal_insertion_combines_prior_with_descendant_evidence() -> Result<(), Report> {
  let gtr = make_nonuniform_gtr()?;
  let alignment = ">A\n---\n>B\n---\n>C\nAAA\n>E\nACN\n>D\nGGG\n";
  let c = gtr.expQt(0.15);
  let e = gtr.expQt(0.3);
  let mut expected = 3.0 * gtr.pi()[2].ln();
  let mut posteriors = Vec::new();
  for other in [Some(0), Some(1), None] {
    let mut row = gtr.pi() * &c.row(0);
    if let Some(i) = other {
      row *= &e.row(i);
    }
    expected += row.sum().ln();
    posteriors.push(&row / row.sum());
  }
  for length in [0.1, 0.5] {
    let tree = format!("((A:0.3,(B:0.25,(C:0.15,E:0.3)CE:{length})BC:0.2)ABC:0.25,D:0.4)root;");
    let (dense_lh, dense) = run_dense_marginal_with_newick(&tree, alignment, &gtr)?;
    let (sparse_lh, sparse) = run_sparse_marginal_with_newick(&tree, alignment, &gtr)?;
    pretty_assert_abs_diff_eq!(expected, dense_lh, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(expected, sparse_lh, epsilon = 1e-12);
    let parsed = nwk_read(tree.as_bytes())?;
    let key = parsed
      .graph
      .get_nodes()
      .find(|node| parsed.names[node.key()] == *"CE")
      .unwrap()
      .key();
    let (_, edge) = parsed.graph.node_parent(key)?.unwrap();
    assert_eq!(vec![(0, 3)], sparse.edges.backward[&edge].origins);
    assert_eq!(vec![(0, 3)], dense.node_states[&key].seq.origins);
    let dense_objective =
      OptimizationContribution::from_dense(&gtr, &dense.edges.backward[&edge], &dense.edges.forward[&edge]);
    let sparse_objective =
      OptimizationContribution::from_sparse(&gtr, &sparse.edges.backward[&edge], &sparse.edges.forward[&edge])?;
    for objective in [dense_objective, sparse_objective] {
      pretty_assert_abs_diff_eq!(0.0, objective.zero_branch_length_derivative(), epsilon = 1e-15);
    }
    let inserted = &sparse.partition.obs_edges[&edge].indels[0].seq;
    for (pos, posterior) in posteriors.iter().enumerate() {
      assert_eq!(gtr.pi().view(), dense.edges.forward[&edge].msg_to_child.dis.row(pos));
      assert_eq!(
        gtr.pi().as_slice(),
        sparse.edges.forward[&edge].msg_to_child.profile_at(pos, inserted[pos])
      );
      let actual = sparse.node_states[&key].profile.profile_at(pos, inserted[pos]).unwrap();
      pretty_assert_abs_diff_eq!(posterior.as_slice().unwrap(), actual, epsilon = 1e-12);
      pretty_assert_abs_diff_eq!(
        posterior.view(),
        dense.node_states[&key].profile.dis.row(pos),
        epsilon = 1e-12
      );
    }
  }
  Ok(())
}

pub(in crate::partition::marginal) fn repeated_insertion_cases(
  gtr: &GTR,
) -> Result<(&'static str, [(String, f64); 2]), Report> {
  let tree = "((A:0.2,B:0.3)AB:0.15,(C:0.1,D:0.25)CD:0.2,E:0.4)root;";
  let data = ">A\nT-T\n>B\nTAT\n>C\nT-T\n>D\nTGT\n>E\nT-T\n";
  let masked = data.replace('-', "N");
  let flanks = ">A\nTT\n>B\nTT\n>C\nTT\n>D\nTT\n>E\nTT\n";
  let (flank_lh, _) = run_dense_marginal_with_newick(tree, flanks, gtr)?;
  let expected = flank_lh + (gtr.pi()[0] * gtr.pi()[2]).ln();
  let connected = flank_lh + (gtr.pi()[0] * gtr.expQt(0.3 + 0.15 + 0.2 + 0.25)[[2, 0]]).ln();
  assert!((connected - expected).abs() > 1e-3);
  Ok((tree, [(data.to_owned(), expected), (masked, connected)]))
}

#[test]
fn repeated_insertions_below_a_gapped_root_have_separate_priors() -> Result<(), Report> {
  let gtr = make_nonuniform_gtr()?;
  let (tree, cases) = repeated_insertion_cases(&gtr)?;
  for (alignment, likelihood) in cases {
    let (dense, _) = run_dense_marginal_with_newick(tree, &alignment, &gtr)?;
    let (sparse, _) = run_sparse_marginal_with_newick(tree, &alignment, &gtr)?;
    pretty_assert_abs_diff_eq!(likelihood, dense, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(likelihood, sparse, epsilon = 1e-12);
  }
  Ok(())
}
