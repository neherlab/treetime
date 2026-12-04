#[cfg(test)]
mod tests {
  use crate::test_utils::{recovery_check, require_passed, run_replicates};
  use eyre::Report;
  use helpers::{BASE_SEED, VARIANTS, MARGIN, REPLICATE_COUNT, SIMULATED_RATES, replicate_log_ratios};
  use itertools::Itertools;
  use treetime_simulation::FALSE_FAIL_RATE;
  use treetime_utils::cast::ToF64Exact;

  #[test]
  fn test_sim_ancestral_rate_recovers_the_simulated_rate() -> Result<(), Report> {
    let alpha = FALSE_FAIL_RATE / (SIMULATED_RATES.len() * VARIANTS.len()).to_f64_exact();
    let checks = SIMULATED_RATES
      .iter()
      .map(|&rate| {
        let replicates = run_replicates(BASE_SEED, REPLICATE_COUNT, |seed| replicate_log_ratios(seed, rate))?;
        VARIANTS
          .iter()
          .enumerate()
          .map(|(index, variant)| {
            let log_ratios = replicates.iter().map(|ratios| ratios[index]).collect_vec();
            recovery_check(
              &format!("log ratio of the estimated and the true rate, simulated rate {rate} per year, {variant}"),
              &log_ratios,
              MARGIN,
              alpha,
            )
          })
          .collect::<Result<Vec<_>, Report>>()
      })
      .flatten_ok()
      .try_collect::<_, Vec<_>, _>()?;
    require_passed(&checks)
  }

  mod helpers {
    use crate::ancestral::__tests__::test_sim_ancestral_calibration::tests::helpers::ancestral_case;
    use crate::ancestral::params::{AncestralParams, MethodAncestral};
    use crate::ancestral::pipeline::run;
    use crate::cancel::NoopCancel;
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::marginal::sample::SampleMode;
    use crate::progress::NoopProgress;
    use crate::test_utils::{SimulatedCase, ancestral_input};
    use eyre::Report;
    use itertools::Itertools;
    use treetime_graph::key_map::EdgeMap;
    use treetime_simulation::branch_lengths::exact;
    use treetime_utils::make_internal_error;

    pub(super) const SIMULATED_RATES: [f64; 2] = [0.05, 0.4];
    pub(super) const VARIANTS: [&str; 4] = [
      "sparse on the time tree",
      "dense on the time tree",
      "sparse on exact divergence lengths",
      "dense on exact divergence lengths",
    ];
    pub(super) const REPLICATE_COUNT: usize = 48;
    pub(super) const BASE_SEED: u64 = 1;
    pub(super) const MARGIN: f64 = 0.05;
    const SITES: usize = 2000;

    pub(super) fn replicate_log_ratios(seed: u64, rate: f64) -> Result<Vec<f64>, Report> {
      let mut spec = ancestral_case(seed, SITES)?;
      spec.mu = rate;
      let case = spec.simulate()?;
      let time_tree = case.tree.edge_durations();
      let divergence = exact(&time_tree, &case.model)?;
      [
        (&time_tree, false, rate),
        (&time_tree, true, rate),
        (&divergence, false, 1.0),
        (&divergence, true, 1.0),
      ]
      .into_iter()
      .map(|(lengths, dense, true_rate)| Ok((estimated_rate(&case, lengths, dense)? / true_rate).ln()))
      .try_collect()
    }

    fn estimated_rate(case: &SimulatedCase, lengths: &EdgeMap<f64>, dense: bool) -> Result<f64, Report> {
      let input = ancestral_input(&case.tree, &case.sequences.sequences, lengths, &GtrModel::Infer)?;
      let params = AncestralParams {
        method: MethodAncestral::Marginal,
        dense: Some(dense),
        include_leaves: false,
        report_ambiguous: false,
        impute_missing_data: false,
        seed: 0,
        sample_from_profile: SampleMode::Argmax,
      };
      let output = run(&params, input, None, &NoopCancel, &NoopProgress, &NoopProgress)?;
      let [partition] = output.partitions.as_slice() else {
        return make_internal_error!("A run on one alignment gave {} partitions", output.partitions.len());
      };
      let Some(model) = partition.model.as_ref() else {
        return make_internal_error!("A marginal run gave no model");
      };
      Ok(model.gtr().mu())
    }
  }
}
