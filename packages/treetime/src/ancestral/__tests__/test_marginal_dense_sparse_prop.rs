#[cfg(test)]
mod tests {
  use crate::ancestral::__tests__::prop_generators::input::arb_marginal_input_no_gaps;
  use crate::ancestral::__tests__::prop_marginal_support::tests::{
    run_dense_marginal_for_input, run_sparse_marginal_for_input,
  };
  use crate::test_utils::{NUC_ALPHABET, sparse_log_lh_accuracy};
  use proptest::prelude::*;

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(30))]

    #[test]
    fn test_prop_marginal_dense_sparse_gap_free_consistency(input in arb_marginal_input_no_gaps(4, 10)) {
      let (log_lh_dense, _) = run_dense_marginal_for_input(&input).unwrap();
      let (log_lh_sparse, _) = run_sparse_marginal_for_input(&input).unwrap();

      let accuracy = 1e-14 * log_lh_dense.abs() + sparse_log_lh_accuracy(input.alignment.iter().map(|record| &record.seq), &NUC_ALPHABET);
      prop_assert!(
        (log_lh_dense - log_lh_sparse).abs() <= accuracy,
        "dense {log_lh_dense} and sparse {log_lh_sparse} differ by more than {accuracy}"
      );
    }
  }
}
