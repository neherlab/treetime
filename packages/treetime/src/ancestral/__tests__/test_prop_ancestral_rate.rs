#[cfg(test)]
mod tests {
  use crate::test_utils::arb_simulated_case;
  use helpers::{lengths_above_floor, reconstruct, scale_factor, scaled};
  use proptest::prelude::{ProptestConfig, any, prop_assert, prop_assert_eq, proptest};
  use treetime_utils::prop_assert_abs_diff_eq;

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn test_prop_ancestral_rate_preserves_the_reconstruction_under_branch_scaling(
      spec in arb_simulated_case(),
      dense in any::<bool>(),
      position in 0.0..1.0_f64,
    ) {
      let case = spec.simulate().expect("a case of the strategy simulates");
      let lengths = lengths_above_floor(&case, spec.length).expect("the simulated tree has branch lengths");
      let factor = scale_factor(&lengths, spec.length, position);

      let base = reconstruct(&case, &lengths, dense, None).expect("ancestral runs");
      let rescaled = reconstruct(&case, &scaled(&lengths, factor), dense, None).expect("ancestral runs");

      prop_assert_eq!(&base.sequences, &rescaled.sequences, "the reconstruction changes under the factor {}", factor);
      prop_assert_abs_diff_eq!(base.mu.ln(), (factor * rescaled.mu).ln(), epsilon = 1e-4);
    }

    #[test]
    fn test_prop_ancestral_rate_is_a_local_likelihood_maximum(
      spec in arb_simulated_case(),
      dense in any::<bool>(),
    ) {
      let case = spec.simulate().expect("a case of the strategy simulates");
      let lengths = lengths_above_floor(&case, spec.length).expect("the simulated tree has branch lengths");
      let estimated = reconstruct(&case, &lengths, dense, None).expect("ancestral runs");

      let above = reconstruct(&case, &lengths, dense, Some(estimated.mu * 0.01_f64.exp())).expect("ancestral runs");
      let below = reconstruct(&case, &lengths, dense, Some(estimated.mu * (-0.01_f64).exp())).expect("ancestral runs");

      let tolerance = 1e-9 * estimated.log_lh.abs();
      prop_assert!(
        above.log_lh <= estimated.log_lh + tolerance && below.log_lh <= estimated.log_lh + tolerance,
        "a rate 1% off the estimate {} has a higher log likelihood: {} above, {} below, {} at the estimate",
        estimated.mu,
        above.log_lh,
        below.log_lh,
        estimated.log_lh
      );
    }
  }

  mod helpers {
    use crate::ancestral::params::{AncestralParams, MethodAncestral};
    use crate::ancestral::pipeline::run;
    use crate::cancel::NoopCancel;
    use crate::constants::MIN_BRANCH_LENGTH_FRACTION;
    use crate::gtr::get_gtr::{GtrModel, TN93Params};
    use crate::partition::marginal::sample::SampleMode;
    use crate::progress::NoopProgress;
    use crate::seq::mutation::Mutation;
    use crate::test_utils::{SimulatedCase, ancestral_input};
    use eyre::Report;
    use ordered_float::OrderedFloat;
    use treetime_graph::key_map::EdgeMap;
    use treetime_primitives::Seq;
    use treetime_simulation::branch_lengths::exact;
    use treetime_utils::cast::ToF64Exact;
    use treetime_utils::make_internal_report;

    const LARGEST_FACTOR: f64 = 1e6;

    const SMALLEST_FACTOR: f64 = 1e-6;

    pub(super) struct Reconstruction {
      pub(super) mu: f64,
      pub(super) log_lh: f64,
      pub(super) sequences: (Seq, EdgeMap<Vec<Mutation>>),
    }

    pub(super) fn lengths_above_floor(case: &SimulatedCase, sites: usize) -> Result<EdgeMap<f64>, Report> {
      let lowest = 2.0 * floor(sites);
      Ok(
        exact(&case.tree.edge_durations(), &case.model)?
          .into_iter()
          .map(|(edge, length)| (edge, length.max(lowest)))
          .collect(),
      )
    }

    pub(super) fn scale_factor(lengths: &EdgeMap<f64>, sites: usize, position: f64) -> f64 {
      let shortest = lengths
        .values()
        .copied()
        .min_by_key(|&length| OrderedFloat(length))
        .unwrap_or(1.0);
      let smallest = SMALLEST_FACTOR.max(2.0 * floor(sites) / shortest);
      (smallest.ln() + position * (LARGEST_FACTOR.ln() - smallest.ln())).exp()
    }

    pub(super) fn scaled(lengths: &EdgeMap<f64>, factor: f64) -> EdgeMap<f64> {
      lengths.iter().map(|(edge, length)| (edge, factor * length)).collect()
    }

    pub(super) fn reconstruct(
      case: &SimulatedCase,
      lengths: &EdgeMap<f64>,
      dense: bool,
      mu: Option<f64>,
    ) -> Result<Reconstruction, Report> {
      let model = GtrModel::TN93(TN93Params {
        mu,
        kappa1: 2.0,
        kappa2: 3.0,
        ..TN93Params::default()
      });
      let input = ancestral_input(&case.tree, &case.sequences.sequences, lengths, &model)?;
      let params = AncestralParams {
        method: MethodAncestral::Marginal,
        dense: Some(dense),
        include_leaves: true,
        report_ambiguous: false,
        impute_missing_data: false,
        seed: 0,
        sample_from_profile: SampleMode::Argmax,
      };
      let output =
        run(&params, input, None, &NoopCancel, &NoopProgress, &NoopProgress).map_err(|error| error.into_report())?;
      let partition = output
        .partitions
        .first()
        .ok_or_else(|| make_internal_report!("one alignment gives one partition"))?;
      let mu = partition
        .model
        .as_ref()
        .ok_or_else(|| make_internal_report!("a marginal run fits a model"))?
        .gtr()
        .mu();
      let log_lh = partition
        .log_lh
        .ok_or_else(|| make_internal_report!("a marginal run has a likelihood"))?
        .value();
      let sequences = output
        .alignments
        .into_iter()
        .next()
        .and_then(|alignment| alignment.sequences)
        .ok_or_else(|| make_internal_report!("ancestral returns sequences"))?;
      Ok(Reconstruction {
        mu,
        log_lh,
        sequences: (sequences.root_sequence, sequences.edge_mutations),
      })
    }

    fn floor(sites: usize) -> f64 {
      MIN_BRANCH_LENGTH_FRACTION / sites.to_f64_exact()
    }
  }
}
