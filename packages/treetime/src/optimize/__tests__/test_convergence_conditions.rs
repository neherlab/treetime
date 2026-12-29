#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::__tests__::test_convergence::test_convergence_support::tests::{
    TREE_NEWICK, setup_dense_reconstruction, setup_reconstruction, simple_alignment,
  };
  use crate::optimize::indel::IndelPolicy;
  use crate::optimize::iteration::{DAMPING_FLOOR, apply_damping};
  use crate::optimize::loop_history::ConvergenceReason;
  use crate::optimize::params::OptimizeLoopSettings;
  use crate::optimize::params::{BranchOptMethod, TopologyOps};
  use crate::optimize::partition_rates::PartitionRates;
  use crate::optimize::run_loop::run_optimize_loop;
  use crate::progress::NoopProgress;
  use eyre::Report;
  use num_traits::pow::pow;
  use rstest::rstest;
  use treetime_graph::key_map::EdgeMap;

  use treetime_io::nwk::nwk_read;
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[rustfmt::skip]
  #[rstest]
  #[case::iter_100(  100, DAMPING_FLOOR)]
  #[case::iter_500(  500, DAMPING_FLOOR)]
  #[case::iter_1000(1000, DAMPING_FLOOR)]
  #[trace]
  fn test_convergence_conditions_damping_floor_at_high_iteration(#[case] iteration: usize,
    #[case] expected_old_weight: f64,
  ) -> Result<(), Report> {
    let damping = 0.75;
    let nwk_parsed = nwk_read(b"(A:1.0,B:1.0)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let old_bls = branch_lengths;

    let mut bls: EdgeMap<Option<f64>> = old_bls.keys().map(|key| (key, Some(0.0))).collect();

    apply_damping(&mut bls, &old_bls, damping, iteration);

    for bl in bls.values() {
      pretty_assert_abs_diff_eq!(bl.unwrap(), expected_old_weight, epsilon = 1e-15);
    }
    Ok(())
  }

  #[test]
  fn test_convergence_conditions_damping_uses_exponential_below_crossover() -> Result<(), Report> {
    let damping = 0.75;
    let iteration = 5;
    let expected_old_weight = pow(damping, iteration + 1);
    assert!(expected_old_weight > DAMPING_FLOOR);

    let nwk_parsed = nwk_read(b"(A:1.0,B:1.0)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;

    let old_bls = branch_lengths;

    let mut bls: EdgeMap<Option<f64>> = old_bls.keys().map(|key| (key, Some(0.0))).collect();

    apply_damping(&mut bls, &old_bls, damping, iteration);

    for bl in bls.values() {
      pretty_assert_abs_diff_eq!(bl.unwrap(), expected_old_weight, epsilon = 1e-15);
    }
    Ok(())
  }

  #[test]
  fn test_convergence_conditions_converged_reason() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let names_tt_6 = names.clone();
    let result = run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 20,
        dp: 0.1,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths,
      names_tt_6,
      &NoopCancel,
      &NoopProgress,
    )?;

    let (iter, reason) = result.stopped_at.expect("loop should have stopped");
    assert!(
      reason == ConvergenceReason::Converged || reason == ConvergenceReason::Oscillating,
      "Expected Converged or Oscillating on toy tree, got {reason:?} at iteration {iter}"
    );
    Ok(())
  }

  #[test]
  fn test_convergence_conditions_worsened_reverts_to_best() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let names_tt_5 = names.clone();
    let result = run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 50,
        dp: 0.0,
        damping: 0.0,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths,
      names_tt_5,
      &NoopCancel,
      &NoopProgress,
    )?;

    match result.stopped_at {
      Some((iter, ConvergenceReason::Worsened)) => {
        assert!(iter >= 2, "Worsened should not fire before iteration 2, got {iter}");
        let best_lh = result
          .trace
          .iter()
          .map(|row| row.log_lh.value())
          .fold(f64::NEG_INFINITY, f64::max);
        let trigger_lh = result.trace[iter].log_lh.value();
        assert!(
          trigger_lh < best_lh,
          "Trigger LH ({trigger_lh:.6}) should be less than best LH ({best_lh:.6})"
        );
      },
      other => panic!("Expected Worsened on undamped toy tree, got {other:?}"),
    }
    Ok(())
  }

  #[test]
  fn test_convergence_conditions_worsened_rollback_reproduces_best_lh() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let names_tt_4 = names.clone();
    let result = run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 50,
        dp: 0.0,
        damping: 0.0,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Exclude,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths,
      names_tt_4,
      &NoopCancel,
      &NoopProgress,
    )?;

    let (_iter, reason) = result.stopped_at.expect("loop should stop");
    assert_eq!(ConvergenceReason::Worsened, reason);

    let best_lh = result
      .trace
      .iter()
      .map(|row| row.log_lh.value())
      .fold(f64::NEG_INFINITY, f64::max);

    let marginal_bl = branch_lengths_or_zero(&result.branch_lengths);
    let (_, log_lh) = result.partitions.marginal_update(&graph, &marginal_bl, &NoopCancel)?;
    pretty_assert_abs_diff_eq!(log_lh.value(), best_lh, epsilon = 1e-9);
    Ok(())
  }

  #[test]
  fn test_convergence_conditions_oscillation_detection() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let names_tt_3 = names.clone();
    let result = run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 50,
        dp: 1.0,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths,
      names_tt_3,
      &NoopCancel,
      &NoopProgress,
    )?;

    let (iter, reason) = result.stopped_at.expect("loop should have stopped");
    assert!(
      reason == ConvergenceReason::Converged || reason == ConvergenceReason::Oscillating,
      "Expected early stop with dp=1.0, got {reason:?} at iteration {iter}"
    );
    assert!(iter < 10, "Expected early stop, got iteration {iter}");
    Ok(())
  }

  #[test]
  fn test_convergence_conditions_exhausts_max_iter() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let max_iter = 2;
    let names_tt_2 = names.clone();
    let result = run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter,
        dp: 0.0,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths,
      names_tt_2,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert_eq!(max_iter + 1, result.trace.len());
    assert!(
      result.stopped_at.is_none(),
      "Should exhaust max_iter=2 without stopping"
    );
    Ok(())
  }

  #[test]
  fn test_convergence_conditions_dense_only_converges() -> Result<(), Report> {
    let aln = simple_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;

    let reconstruction = setup_dense_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let names_tt_1 = names.clone();
    let result = run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 10,
        dp: 0.1,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
      branch_lengths,
      names_tt_1,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert!(
      result.stopped_at.is_some(),
      "Dense-only optimization should converge within 10 iterations"
    );
    Ok(())
  }
}
