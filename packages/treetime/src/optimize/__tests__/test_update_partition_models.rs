#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::gtr::gamma::NO_RATE_VARIATION;
  use crate::gtr::get_gtr::{GtrModel, GtrModelName, JC69Params};
  use crate::gtr::gtr::Mu;
  use crate::gtr::infer_gtr::common::{GtrSharing, InferGtrOptions, InferGtrResult, infer_gtr_group};
  use crate::gtr::refinement::build_gtr_from_inference;
  use crate::optimize::partition_models::{ModelUpdate, update_partition_models};
  use crate::optimize::partition_rates::{PartitionRates, step_partition_rates};
  use crate::progress::NoopProgress;
  use eyre::Report;
  use helpers::{
    CHERRY_LENGTHS, cherry, jc69_cherry_constrained_rates, ratio_standard_error, simulated_cherry, single_partition,
  };
  use ndarray::Array1;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::num::NonZeroUsize;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::{pretty_assert_abs_diff_eq, pretty_assert_relative_eq};

  #[rustfmt::skip]
  #[rstest]
  #[case::free_mean_below_one(              [10, 50],  [100, 200])]
  #[case::free_mean_above_one(              [60, 100], [100, 200])]
  #[case::maximum_past_an_inflection_point( [30, 60],  [1000, 100])]
  #[trace]
  fn test_update_partition_models_maximizes_the_log_lh_under_a_unit_site_weighted_mean(
    #[case] differences: [usize; 2],
    #[case] sites: [usize; 2],
  ) -> Result<(), Report> {
    let cherry = cherry(
      &differences,
      &sites,
      &GtrModel::JC69(JC69Params::default()),
      NO_RATE_VARIATION,
    )?;
    let update = ModelUpdate {
      model_names: vec![GtrModelName::JC69; 2],
      ..ModelUpdate::default()
    };

    let partitions = update_partition_models(
      cherry.partitions,
      &cherry.graph,
      &cherry.lengths,
      &update,
      &NoopCancel,
      &NoopProgress,
    )?;

    let rates: Array1<f64> = partitions.rates().into_iter().collect();
    let expected = jc69_cherry_constrained_rates(differences, sites);
    pretty_assert_relative_eq!(expected, rates, max_relative = 1e-6);
    let mean =
      (sites[0].to_f64_exact() * rates[0] + sites[1].to_f64_exact() * rates[1]) / (sites[0] + sites[1]).to_f64_exact();
    pretty_assert_abs_diff_eq!(1.0, mean, epsilon = 1e-12);
    Ok(())
  }

  #[test]
  #[expect(clippy::float_cmp, reason = "a run with one partition keeps its rate at exactly 1")]
  fn test_update_partition_models_one_partition_keeps_rate_and_fits_w_and_pi_from_expected_counts() -> Result<(), Report>
  {
    let fixture = single_partition(&GtrModel::Infer)?;
    let counts = fixture
      .partitions
      .transition_counts(&[0], &fixture.graph, &fixture.lengths)?;
    let result = infer_gtr_group(
      &[&counts[0]],
      GtrSharing::default(),
      &InferGtrOptions::default(),
      &NoopProgress,
    )?
    .remove(0);
    let expected = build_gtr_from_inference(
      4,
      &InferGtrResult {
        mu: Mu::Normalized(1.0),
        ..result
      },
    )?;
    let update = ModelUpdate {
      model_names: vec![GtrModelName::Infer],
      ..ModelUpdate::default()
    };

    let partitions = update_partition_models(
      fixture.partitions,
      &fixture.graph,
      &fixture.lengths,
      &update,
      &NoopCancel,
      &NoopProgress,
    )?;

    let actual = partitions
      .iter()
      .next()
      .expect("the set has one partition")
      .gtr()
      .clone();
    assert_eq!(1.0, actual.mu());
    assert_eq!(expected.W(), actual.W());
    assert_eq!(expected.pi(), actual.pi());
    Ok(())
  }

  #[test]
  fn test_update_partition_models_one_partition_keeps_the_given_rate_of_a_named_model() -> Result<(), Report> {
    let given_rate = 2.0;
    let fixture = single_partition(&GtrModel::JC69(JC69Params {
      mu: Some(given_rate),
      ..JC69Params::default()
    }))?;
    let update = ModelUpdate {
      model_names: vec![GtrModelName::JC69],
      ..ModelUpdate::default()
    };

    let partitions = update_partition_models(
      fixture.partitions,
      &fixture.graph,
      &fixture.lengths,
      &update,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert_eq!(vec![given_rate], partitions.rates());
    Ok(())
  }

  #[test]
  fn test_update_partition_models_rate_and_shape_step_does_not_lower_the_log_lh() -> Result<(), Report> {
    let cherry = cherry(
      &[10, 50],
      &[100, 200],
      &GtrModel::JC69(JC69Params::default()),
      NonZeroUsize::new(4).unwrap(),
    )?;
    let (partitions, before) = cherry
      .partitions
      .marginal_update(&cherry.graph, &cherry.lengths, &NoopCancel)?;

    let stepped = step_partition_rates(
      &cherry.graph,
      partitions,
      PartitionRates::Estimate,
      &cherry.lengths,
      &NoopCancel,
      &NoopProgress,
    )?;

    let (_, after) = stepped.marginal_update(&cherry.graph, &cherry.lengths, &NoopCancel)?;
    assert!(
      after.value() >= before.value(),
      "the step lowered the log-likelihood from {} to {}",
      before.value(),
      after.value()
    );
    Ok(())
  }

  #[test]
  fn test_update_partition_models_recovers_a_simulated_rate_ratio() -> Result<(), Report> {
    let true_rates = [0.5, 1.5];
    let cherry = simulated_cherry(true_rates, 3000)?;
    let update = ModelUpdate {
      model_names: vec![GtrModelName::JC69; 2],
      ..ModelUpdate::default()
    };

    let partitions = update_partition_models(
      cherry.partitions,
      &cherry.graph,
      &cherry.lengths,
      &update,
      &NoopCancel,
      &NoopProgress,
    )?;

    let rates = partitions.rates();
    let expected_ratio = true_rates[1] / true_rates[0];
    let standard_error = ratio_standard_error(true_rates, CHERRY_LENGTHS, 3000);
    let deviation = (rates[1] / rates[0] - expected_ratio).abs();
    assert!(
      deviation < 4.0 * standard_error,
      "the fitted ratio {} lies {deviation} from {expected_ratio}, more than 4 standard errors of {standard_error}",
      rates[1] / rates[0]
    );
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::branch_lengths::branch_lengths_or_zero;
    use crate::cancel::NoopCancel;
    use crate::gtr::gamma::NO_RATE_VARIATION;
    use crate::gtr::get_gtr::{GtrModel, JC69Params};
    use crate::partition::create::Representation;
    use crate::partition::set::PartitionSet;
    use crate::test_utils::{leaf_seq_inputs, ranged_partition_set, sequence_source};
    use eyre::Report;
    use ndarray::{Array1, array};
    use ordered_float::OrderedFloat;
    use rand::{Rng, RngExt};
    use std::f64::consts::GOLDEN_RATIO;
    use std::num::NonZeroUsize;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::EdgeMap;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::{AlignmentRecord, Seq};
    use treetime_utils::cast::ToF64Exact;
    use treetime_utils::sync::random::get_random_number_generator;

    const CHERRY: &str = "(A:0.1,B:0.2)R;";
    const ORACLE_GRID: usize = 100_000;
    const ORACLE_REFINEMENTS: usize = 200;
    pub(super) const CHERRY_LENGTHS: [f64; 2] = [0.1, 0.2];
    const SIMULATION_SEED: u64 = 20261204;
    const BASES: [u8; 4] = *b"ACGT";

    pub(super) struct Cherry {
      pub(super) graph: Graph,
      pub(super) lengths: EdgeMap<f64>,
      pub(super) partitions: PartitionSet,
    }

    pub(super) fn cherry(
      differences: &[usize],
      sites: &[usize],
      model: &GtrModel,
      gamma_categories: NonZeroUsize,
    ) -> Result<Cherry, Report> {
      let a = "A".repeat(sites.iter().sum());
      let b: String = differing_sites(differences, sites).collect();
      cherry_with_sequences(&a, &b, sites, model, gamma_categories)
    }

    pub(super) fn simulated_cherry(rates: [f64; 2], sites: usize) -> Result<Cherry, Report> {
      let mut rng = get_random_number_generator(SIMULATION_SEED);
      let mut a = String::new();
      let mut b = String::new();
      for rate in rates {
        for _ in 0..sites {
          let root = rng.random_range(0..4);
          a.push(char::from(BASES[evolve(&mut rng, root, rate * CHERRY_LENGTHS[0])]));
          b.push(char::from(BASES[evolve(&mut rng, root, rate * CHERRY_LENGTHS[1])]));
        }
      }
      cherry_with_sequences(
        &a,
        &b,
        &[sites, sites],
        &GtrModel::JC69(JC69Params::default()),
        NO_RATE_VARIATION,
      )
    }

    pub(super) fn single_partition(model: &GtrModel) -> Result<Cherry, Report> {
      let parsed = nwk_read("((A:0.08,B:0.12)AB:0.05,(C:0.1,D:0.07)CD:0.04)R;".as_bytes())?;
      let records = [
        ("A", "ACGTTGCAACGTAAGGCCTTACGGTACCAGTA"),
        ("B", "ACGATGCAACTTAAGGCCTAACGGTACCAGTT"),
        ("C", "ACCTTGGAACGTAAGCCCTTACGCTACGAGTA"),
        ("D", "TCCTTGGAACGAAAGCCGTTACGCTACGAGCA"),
      ];
      let records = records
        .iter()
        .map(|(name, seq)| {
          Ok(AlignmentRecord {
            name: (*name).to_owned(),
            seq: Seq::try_from_str(seq)?,
          })
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
      let source = sequence_source(
        Alphabet::default(),
        leaf_seq_inputs(&parsed.graph, &parsed.names, records),
      )?;
      let partitions = ranged_partition_set(
        Representation::Dense,
        model,
        &parsed.graph,
        source,
        &["1-32"],
        NO_RATE_VARIATION,
        &lengths,
      )?
      .marginal_update(&parsed.graph, &lengths, &NoopCancel)?
      .0;
      Ok(Cherry {
        graph: parsed.graph,
        lengths,
        partitions,
      })
    }

    pub(super) fn jc69_cherry_constrained_rates(differences: [usize; 2], sites: [usize; 2]) -> Array1<f64> {
      let weights = sites.map(ToF64Exact::to_f64_exact);
      let total = weights[0] + weights[1];
      let second_rate = |first: f64| (total - weights[0] * first) / weights[1];
      let log_lh = |first: f64| {
        jc69_cherry_log_lh(differences[0], sites[0], first)
          + jc69_cherry_log_lh(differences[1], sites[1], second_rate(first))
      };
      let upper = total / weights[0];
      let width = upper / ORACLE_GRID.to_f64_exact();
      let best = (1..ORACLE_GRID)
        .max_by_key(|&index| OrderedFloat(log_lh(index.to_f64_exact() * width)))
        .unwrap_or(1)
        .to_f64_exact();
      let (mut lower, mut upper) = ((best - 1.0) * width, (best + 1.0) * width);
      for _ in 0..ORACLE_REFINEMENTS {
        let inner_lower = upper - (upper - lower) / GOLDEN_RATIO;
        let inner_upper = lower + (upper - lower) / GOLDEN_RATIO;
        if log_lh(inner_lower) < log_lh(inner_upper) {
          lower = inner_lower;
        } else {
          upper = inner_upper;
        }
      }
      let first = f64::midpoint(lower, upper);
      array![first, second_rate(first)]
    }

    fn jc69_cherry_log_lh(differences: usize, sites: usize, rate: f64) -> f64 {
      let total_length: f64 = CHERRY_LENGTHS.iter().sum();
      let decay = (-4.0 / 3.0 * rate * total_length).exp();
      (sites - differences).to_f64_exact() * (0.25 + 0.75 * decay).ln()
        + differences.to_f64_exact() * (0.25 - 0.25 * decay).ln()
    }

    pub(super) fn ratio_standard_error(rates: [f64; 2], lengths: [f64; 2], sites: usize) -> f64 {
      let total = lengths[0] + lengths[1];
      let relative_variance: f64 = rates
        .iter()
        .map(|rate| {
          let distance = rate * total;
          let p = 0.75 * (1.0 - (-4.0 / 3.0 * distance).exp());
          let slope = 1.0 / (1.0 - 4.0 / 3.0 * p);
          slope * slope * p * (1.0 - p) / sites.to_f64_exact() / (distance * distance)
        })
        .sum();
      rates[1] / rates[0] * relative_variance.sqrt()
    }

    fn cherry_with_sequences(
      a: &str,
      b: &str,
      sites: &[usize],
      model: &GtrModel,
      gamma_categories: NonZeroUsize,
    ) -> Result<Cherry, Report> {
      let parsed = nwk_read(CHERRY.as_bytes())?;
      let records = vec![
        AlignmentRecord {
          name: "A".to_owned(),
          seq: Seq::try_from_str(a)?,
        },
        AlignmentRecord {
          name: "B".to_owned(),
          seq: Seq::try_from_str(b)?,
        },
      ];
      let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
      let source = sequence_source(
        Alphabet::default(),
        leaf_seq_inputs(&parsed.graph, &parsed.names, records),
      )?;
      let &[first, second] = sites else {
        panic!("the cherry has two partitions, got {} site counts", sites.len());
      };
      let ranges = [format!("1-{first}"), format!("{}-{}", first + 1, first + second)];
      let ranges = [ranges[0].as_str(), ranges[1].as_str()];
      let partitions = ranged_partition_set(
        Representation::Dense,
        model,
        &parsed.graph,
        source,
        &ranges,
        gamma_categories,
        &lengths,
      )?;
      Ok(Cherry {
        graph: parsed.graph,
        lengths,
        partitions,
      })
    }

    fn differing_sites<'a>(differences: &'a [usize], sites: &'a [usize]) -> impl Iterator<Item = char> + 'a {
      differences
        .iter()
        .zip(sites)
        .flat_map(|(&different, &count)| (0..count).map(move |site| if site < different { 'C' } else { 'A' }))
    }

    fn evolve(rng: &mut impl Rng, state: usize, distance: f64) -> usize {
      let stay = 0.25 + 0.75 * (-4.0 / 3.0 * distance).exp();
      if rng.random::<f64>() < stay {
        state
      } else {
        (state + rng.random_range(1..4)) % 4
      }
    }
  }
}
