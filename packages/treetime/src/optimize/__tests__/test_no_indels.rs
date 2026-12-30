#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::__tests__::test_convergence::test_convergence_support::tests::{
    TREE_NEWICK, setup_reconstruction, simple_alignment,
  };
  use crate::optimize::__tests__::test_initial_guess_mode::tests::TREE_ZERO_BL;
  use crate::optimize::__tests__::test_initial_guess_mode::tests::helpers::{
    get_branch_lengths, inject_indel_on_first_edge, setup_dense_with_marginal,
  };
  use crate::optimize::__tests__::test_optimize_indel::tests::{
    inject_indels_on_first_edge, setup_identical_reconstruction,
  };
  use crate::optimize::dispatch::optimize_edge_lengths;
  use crate::optimize::gather::{InitialGuessEvidence, gather_edge_contributions};
  use crate::optimize::indel::{EdgeIndels, IndelPolicy};
  use crate::optimize::params::OptimizeLoopSettings;
  use crate::optimize::params::{BranchOptMethod, InitialGuessMode, TopologyOps};
  use crate::optimize::partition_rates::PartitionRates;
  use crate::optimize::run_loop::{apply_initial_guess_mode, run_optimize_loop};
  use crate::progress::NoopProgress;
  use crate::test_utils::{deletion, sparse_reconstruction_mut};
  use eyre::Report;
  use ndarray::Array1;
  use rstest::rstest;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{LogLh, Seq};
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[test]
  fn test_no_indels_drops_indel_contribution_from_likelihood() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_with_names = nwk_parsed.names.clone();
    let mut graph_with = nwk_parsed.graph;
    let mut branch_lengths_with = nwk_parsed.branch_lengths;
    let mut reconstruction_with = setup_reconstruction(&graph_with, &graph_with_names, &aln, &mut branch_lengths_with)?;

    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_without_names = nwk_parsed.names.clone();
    let mut graph_without = nwk_parsed.graph;
    let mut branch_lengths_without = nwk_parsed.branch_lengths;
    let mut reconstruction_without =
      setup_reconstruction(&graph_without, &graph_without_names, &aln, &mut branch_lengths_without)?;

    let first_edge_key = graph_with.get_edges().collect::<Vec<_>>()[0].key();
    branch_lengths_with.insert(first_edge_key, Some(0.1));
    sparse_reconstruction_mut(&mut reconstruction_with)
      .partition
      .obs_edges_mut()
      .get_mut(first_edge_key)
      .unwrap()
      .indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];

    let first_edge_key_without = graph_without.get_edges().collect::<Vec<_>>()[0].key();
    branch_lengths_without.insert(first_edge_key_without, Some(0.1));
    sparse_reconstruction_mut(&mut reconstruction_without)
      .partition
      .obs_edges_mut()
      .get_mut(first_edge_key_without)
      .unwrap()
      .indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];

    let names_tt_4 = graph_with_names.clone();
    let result_with = run_optimize_loop(
      &mut graph_with,
      reconstruction_with,
      &OptimizeLoopSettings {
        max_iter: 1,
        dp: 0.0,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths_with,
      names_tt_4,
      &NoopCancel,
      &NoopProgress,
    )?;

    let names_tt_3 = graph_without_names.clone();
    let result_without = run_optimize_loop(
      &mut graph_without,
      reconstruction_without,
      &OptimizeLoopSettings {
        max_iter: 1,
        dp: 0.0,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Exclude,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths_without,
      names_tt_3,
      &NoopCancel,
      &NoopProgress,
    )?;

    let with = result_with.trace[0];
    let without = result_without.trace[0];
    assert_eq!(
      LogLh::ZERO,
      without.log_lh_indel,
      "no_indels leaves the indel term out of the trace"
    );
    assert!(
      with.log_lh_indel < LogLh::ZERO,
      "the deletion on the first edge has a negative indel log-likelihood in the trace, got {}",
      with.log_lh_indel.value()
    );
    assert!(
      without.log_lh > with.log_lh,
      "no_indels=true should produce higher likelihood than with indels: {} vs {}",
      without.log_lh.value(),
      with.log_lh.value()
    );
    Ok(())
  }

  #[test]
  fn test_no_indels_optimizer_ignores_indel_counts() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let first_edge_key = graph.get_edges().collect::<Vec<_>>()[0].key();
    branch_lengths.insert(first_edge_key, Some(0.05));
    sparse_reconstruction_mut(&mut reconstruction)
      .partition
      .obs_edges_mut()
      .get_mut(first_edge_key)
      .unwrap()
      .indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];

    let (reconstruction, _) =
      reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;

    let bl_before = branch_lengths.clone();

    let total_length = reconstruction.total_length();
    let contributions = gather_edge_contributions(&graph, &reconstruction)?;
    optimize_edge_lengths(
      &graph,
      total_length,
      &contributions,
      &EdgeIndels::Excluded,
      BranchOptMethod::Brent,
      &mut branch_lengths,
      &NoopCancel,
    )?;

    assert_ne!(bl_before, branch_lengths, "Optimizer should modify branch lengths");
    Ok(())
  }

  #[test]
  fn test_no_indels_matches_no_indel_data() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_no_flag_names = nwk_parsed.names.clone();
    let mut graph_no_flag = nwk_parsed.graph;
    let mut branch_lengths_nf = nwk_parsed.branch_lengths;
    let reconstruction_nf = setup_reconstruction(&graph_no_flag, &graph_no_flag_names, &aln, &mut branch_lengths_nf)?;

    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_flag_names = nwk_parsed.names.clone();
    let mut graph_flag = nwk_parsed.graph;
    let mut branch_lengths_f = nwk_parsed.branch_lengths;
    let reconstruction_f = setup_reconstruction(&graph_flag, &graph_flag_names, &aln, &mut branch_lengths_f)?;

    let names_tt_2 = graph_no_flag_names.clone();
    let result_no_flag = run_optimize_loop(
      &mut graph_no_flag,
      reconstruction_nf,
      &OptimizeLoopSettings {
        max_iter: 3,
        dp: 0.1,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths_nf,
      names_tt_2,
      &NoopCancel,
      &NoopProgress,
    )?;

    let names_tt_1 = graph_flag_names.clone();
    let result_flag = run_optimize_loop(
      &mut graph_flag,
      reconstruction_f,
      &OptimizeLoopSettings {
        max_iter: 3,
        dp: 0.1,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Exclude,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths_f,
      names_tt_1,
      &NoopCancel,
      &NoopProgress,
    )?;

    let expected: Array1<f64> = result_no_flag.trace.iter().map(|row| row.log_lh.value()).collect();
    let actual: Array1<f64> = result_flag.trace.iter().map(|row| row.log_lh.value()).collect();
    pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-10);
    Ok(())
  }

  #[test]
  fn test_no_indels_initial_guess_never_accepts_zero_bl_with_indels() -> Result<(), Report> {
    let (graph, names, mut reconstruction, mut branch_lengths) = setup_dense_with_marginal(TREE_ZERO_BL)?;
    inject_indel_on_first_edge(&graph, &mut reconstruction)?;
    let indels = IndelPolicy::Exclude.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    apply_initial_guess_mode(
      &graph,
      &indels,
      &evidence,
      InitialGuessMode::Never,
      &mut branch_lengths,
      &names,
      &NoopProgress,
    )?;
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::auto(  InitialGuessMode::Auto)]
  #[case::always(InitialGuessMode::Always)]
  #[trace]
  fn test_no_indels_initial_guess_ignores_indel_counts(#[case] mode: InitialGuessMode,
  ) -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_with_indel_names = nwk_parsed.names.clone();
    let graph_with_indel = nwk_parsed.graph;
    let mut branch_lengths_with_indel = nwk_parsed.branch_lengths;
    let mut reconstruction_with_indel = setup_identical_reconstruction(&graph_with_indel, &graph_with_indel_names, &mut branch_lengths_with_indel)?;
    let indels = vec![deletion((0, 2), Seq::try_from_str("AC")?)];
    inject_indels_on_first_edge(
      &graph_with_indel,
      &mut reconstruction_with_indel,
      &indels,
    );

    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_without_indel_names = nwk_parsed.names.clone();
    let graph_without_indel = nwk_parsed.graph;
    let mut branch_lengths_without_indel = nwk_parsed.branch_lengths;
    let reconstruction_without_indel = setup_identical_reconstruction(&graph_without_indel, &graph_without_indel_names, &mut branch_lengths_without_indel)?;

    let indels_with_indel = IndelPolicy::Exclude.edge_indels(&graph_with_indel, &reconstruction_with_indel, &branch_lengths_with_indel)?;
    let evidence_with_indel = InitialGuessEvidence::gather(&graph_with_indel, &reconstruction_with_indel)?;
    apply_initial_guess_mode(&graph_with_indel, &indels_with_indel, &evidence_with_indel, mode, &mut branch_lengths_with_indel, &graph_with_indel_names, &NoopProgress)?;
    let indels_without_indel = IndelPolicy::Exclude.edge_indels(&graph_without_indel, &reconstruction_without_indel, &branch_lengths_without_indel)?;
    let evidence_without_indel = InitialGuessEvidence::gather(&graph_without_indel, &reconstruction_without_indel)?;
    apply_initial_guess_mode(&graph_without_indel, &indels_without_indel, &evidence_without_indel, mode, &mut branch_lengths_without_indel, &graph_without_indel_names, &NoopProgress)?;

    let expected = get_branch_lengths(&graph_without_indel, &branch_lengths_without_indel);
    let actual = get_branch_lengths(&graph_with_indel, &branch_lengths_with_indel);
    assert_eq!(expected, actual);
    Ok(())
  }
}
