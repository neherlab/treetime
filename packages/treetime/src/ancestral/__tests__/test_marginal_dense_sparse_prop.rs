#[cfg(test)]
mod tests {
  use crate::ancestral::__tests__::prop_generators::input::arb_marginal_input_no_gaps;
  use crate::ancestral::__tests__::prop_marginal_support::tests::{
    run_dense_marginal_for_input, run_sparse_marginal_for_input,
  };
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use proptest::prelude::*;
  use proptest::test_runner::RngSeed;
  use treetime_utils::cast::ToF64Exact;

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 30,
      rng_seed: RngSeed::Fixed(1),
      ..ProptestConfig::default()
    })]

    #[test]
    fn test_prop_marginal_dense_sparse_gap_free_consistency(input in arb_marginal_input_no_gaps(4, 10)) {
      let (log_lh_dense, _) = run_dense_marginal_for_input(&input).unwrap();
      let (log_lh_sparse, _) = run_sparse_marginal_for_input(&input).unwrap();

      let budget = input.seq_len.to_f64_exact() * FoldTolerance::default().absolute;
      prop_assert!(
        (log_lh_dense - log_lh_sparse).abs() <= budget,
        "log-likelihoods differ by more than {budget}: dense {log_lh_dense}, sparse {log_lh_sparse}"
      );
    }
  }
}
