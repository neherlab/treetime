#[cfg(test)]
mod tests {
  use super::super::test_dense_sparse_equivalence_support::tests::{
    TREE_NEWICK, gap_free_alignment, setup_dense_only, setup_sparse_only,
  };
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::dispatch::optimize_edge_lengths;
  use crate::optimize::gather::gather_edge_contributions;
  use crate::optimize::indel::IndelPolicy;
  use crate::optimize::params::BranchOptMethod;
  use eyre::Report;
  use rstest::rstest;
  use treetime_io::nwk::nwk_read;
  use treetime_utils::cast::ToF64Exact;

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_dense_optimization_converges(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let aln = gap_free_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let reconstruction = setup_dense_only(&graph, &names, &aln, &branch_lengths)?;

    let (mut reconstruction, initial_lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let initial_lh = initial_lh.value();
    let mut lh_history = vec![initial_lh];

    for _ in 0..50 {
      let total_length = reconstruction.total_length();
      let contributions = gather_edge_contributions(&graph, &reconstruction)?;
      let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
      optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;
      let lh;
      (reconstruction, lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
      let lh = lh.value();
      lh_history.push(lh);
    }

    let final_lh = match lh_history.last() {
      Some(final_lh) => *final_lh,
      None => unreachable!("likelihood history always contains the initial value"),
    };

    assert!(
      final_lh > -100.0 && final_lh < -10.0,
      "Final log-LH {final_lh} should be in range [-100, -10]"
    );

    assert!(
      final_lh >= initial_lh - 1.0,
      "Optimization should not significantly decrease likelihood: initial={initial_lh}, final={final_lh}"
    );

    let last_5: Vec<f64> = lh_history.iter().rev().take(5).copied().collect();
    let mean: f64 = last_5.iter().sum::<f64>() / last_5.len().to_f64_exact();
    let variance: f64 = last_5.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / last_5.len().to_f64_exact();
    assert!(
      variance < 1.0,
      "Optimization should stabilize: variance of last 5 iterations = {variance}"
    );

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_sparse_optimization_converges(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let aln = gap_free_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let reconstruction = setup_sparse_only(&graph, &names, &aln, &branch_lengths)?;

    let (mut reconstruction, initial_lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let initial_lh = initial_lh.value();
    let mut lh_history = vec![initial_lh];

    for _ in 0..50 {
      let total_length = reconstruction.total_length();
      let contributions = gather_edge_contributions(&graph, &reconstruction)?;
      let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
      optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;
      let lh;
      (reconstruction, lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
      let lh = lh.value();
      lh_history.push(lh);
    }

    let final_lh = match lh_history.last() {
      Some(final_lh) => *final_lh,
      None => unreachable!("likelihood history always contains the initial value"),
    };

    assert!(
      final_lh > -100.0 && final_lh < -10.0,
      "Final log-LH {final_lh} should be in range [-100, -10]"
    );

    assert!(
      lh_history.iter().all(|lh| *lh > -200.0 && *lh < 0.0),
      "All log-LH values should be in valid range [-200, 0]: {lh_history:?}"
    );

    let best_lh = lh_history.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(best_lh > -50.0, "Best log-LH {best_lh} should be better than -50");

    Ok(())
  }
}
