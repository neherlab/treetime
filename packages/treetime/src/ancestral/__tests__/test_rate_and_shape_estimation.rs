#[cfg(test)]
mod tests {
  use crate::ancestral::rates::{Alternation, alternate};
  use crate::gtr::get_gtr::{GtrModel, JC69Params};
  use crate::test_utils::RecordingLog;
  use eyre::Report;
  use helpers::{estimate, gains_of_one_more_step};
  use pretty_assertions::assert_eq;
  use treetime_utils::pretty_assert_ulps_eq;

  #[test]
  fn test_rate_and_shape_estimation_ends_at_a_joint_optimum_of_rate_and_shape() -> Result<(), Report> {
    let estimated = estimate(&[GtrModel::Infer])?;

    let gains = gains_of_one_more_step(&estimated.fixture, &estimated.reconstructions[0])?;
    let rounds = estimated.rounds()?;

    assert!(
      gains.rate <= 1e-3 && gains.shape <= 1e-3,
      "one more rate or gamma shape step raises the mixture log likelihood by more than 1e-3: {gains:?}"
    );
    assert!(
      rounds > 1,
      "the case must need more than one round to test the alternation, but it took {rounds}"
    );
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_estimation_keeps_a_given_rate_next_to_an_estimated_one() -> Result<(), Report> {
    let given = GtrModel::JC69(JC69Params {
      mu: Some(2.0),
      ..JC69Params::default()
    });
    let estimated = estimate(&[given, GtrModel::Infer])?;

    let reconstructions = &estimated.reconstructions;
    let gains = gains_of_one_more_step(&estimated.fixture, &reconstructions[1])?;

    pretty_assert_ulps_eq!(2.0, reconstructions[0].model().gtr().mu(), max_ulps = 0);
    assert!(
      gains.rate <= 1e-3,
      "one more rate step raises the mixture log likelihood of the estimated partition by more than 1e-3: {gains:?}"
    );
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_estimation_stops_after_the_last_round_with_a_warning() -> Result<(), Report> {
    let log = RecordingLog::default();
    let expected = (
      Alternation { state: 20, rounds: 20 },
      vec![
        "Rates and gamma shapes: the mixture log likelihood still rose by more than 0.001 in round 20, the last round, \
         so the rates and gamma shapes may not be a joint optimum"
          .to_owned(),
      ],
    );

    let alternation = alternate(
      0_u32,
      |&round| Ok(round + 1),
      |&round| Ok(round),
      |&round| Ok(1e-2 * f64::from(round)),
      &log,
    )?;

    assert_eq!(expected, (alternation, log.warnings()));
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_estimation_keeps_the_better_state_when_a_round_lowers_the_objective() -> Result<(), Report> {
    let log = RecordingLog::default();
    let objective = [0.0, 1.0, 0.99];
    let expected = (
      Alternation { state: 1, rounds: 2 },
      vec![
        "Rates and gamma shapes: round 2 lowered the mixture log likelihood from 1.000000 to 0.990000, so the \
         estimate keeps the rates and gamma shapes from before that round"
          .to_owned(),
      ],
    );

    let alternation = alternate(
      0_usize,
      |&round| Ok(round + 1),
      |&round| Ok(round),
      |&round| Ok(objective[round.min(2)]),
      &log,
    )?;

    assert_eq!(expected, (alternation, log.warnings()));
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::ancestral::rates::estimate_rates_and_shapes;
    use crate::branch_lengths::branch_lengths_or_zero;
    use crate::gtr::gamma::GammaRates;
    use crate::gtr::gamma_shape::optimize_gamma_shape;
    use crate::gtr::get_gtr::GtrModel;
    use crate::gtr::partition_model::PartitionModel;
    use crate::gtr::refinement::{RateRangeEdge, estimate_mixture_rate};
    use crate::gtr::shared_params::SharedParams;
    use crate::partition::create::{PartitionInput, Representation, build_marginal_partitions};
    use crate::partition::marginal::reconstruction::MarginalReconstruction;
    use crate::partition::rate_rule::RateRule;
    use crate::partition::split::ModelSettings;
    use crate::progress::{LogLevel, NoopProgress};
    use crate::test_utils::{RecordingLog, TestDataset, leaf_seq_inputs};
    use eyre::Report;
    use itertools::Itertools;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::EdgeMap;
    use treetime_graph::scope::Inheritance;
    use treetime_io::nwk::nwk_read;
    use treetime_utils::make_internal_report;

    const GAMMA_CATEGORIES: usize = 4;

    const ROUNDS_MESSAGE: &str = "Rates and gamma shapes: estimated together in ";

    pub(super) struct Fixture {
      graph: Graph,
      branch_lengths: EdgeMap<f64>,
    }

    pub(super) struct Estimated {
      pub(super) fixture: Fixture,
      pub(super) reconstructions: Vec<MarginalReconstruction>,
      info: Vec<String>,
    }

    impl Estimated {
      pub(super) fn rounds(&self) -> Result<usize, Report> {
        let rounds = self
          .info
          .iter()
          .find_map(|message| message.strip_prefix(ROUNDS_MESSAGE))
          .and_then(|rest| rest.split_once(' '))
          .ok_or_else(|| make_internal_report!("The estimate logs no round count: {:?}", self.info))?
          .0;
        Ok(rounds.parse()?)
      }
    }

    #[derive(Clone, Copy, Debug)]
    pub(super) struct Gains {
      pub(super) rate: f64,
      pub(super) shape: f64,
    }

    pub(super) fn estimate(models: &[GtrModel]) -> Result<Estimated, Report> {
      let dataset = TestDataset::Flu20;
      let alphabet = Alphabet::default();
      let parse = nwk_read(dataset.tree().as_bytes())?;
      let records = dataset.alignment()?;
      let branch_lengths = branch_lengths_or_zero(&parse.branch_lengths);
      let inputs = models
        .iter()
        .map(|model| PartitionInput {
          model,
          rate: RateRule::Estimated,
          inheritance: Inheritance::ALL,
          alphabet: alphabet.clone(),
          nodes: leaf_seq_inputs(&parse.graph, &parse.names, records.clone()),
        })
        .collect_vec();
      let reconstructions = build_marginal_partitions(
        Representation::Dense,
        inputs,
        ModelSettings {
          gamma_categories: GAMMA_CATEGORIES,
          shared: SharedParams::default(),
        },
        &parse.graph,
        &branch_lengths,
        &NoopProgress,
      )?;
      let estimated = models
        .iter()
        .map(|model| RateRule::Estimated.estimates(model))
        .collect_vec();
      let labels = (1..=models.len())
        .map(|number| format!("Partition {number}"))
        .collect_vec();
      let log = RecordingLog::default();
      let reconstructions = estimate_rates_and_shapes(
        reconstructions,
        &estimated,
        &labels,
        &parse.graph,
        &branch_lengths,
        &log,
      )?;
      Ok(Estimated {
        fixture: Fixture {
          graph: parse.graph,
          branch_lengths,
        },
        reconstructions,
        info: log.messages(LogLevel::Info),
      })
    }

    pub(super) fn gains_of_one_more_step(
      fixture: &Fixture,
      reconstruction: &MarginalReconstruction,
    ) -> Result<Gains, Report> {
      let view = reconstruction.view();
      let model = view.model();
      let log_lh = |candidate: &PartitionModel| view.mixture_log_lh(candidate, &fixture.graph, &fixture.branch_lengths);
      let at_final = log_lh(model)?.value();
      let rate = estimate_mixture_rate(model, log_lh, RateRangeEdge::Expand, &NoopProgress)?;
      let after_rate = log_lh(&model.clone().with_mu(rate.mu)?)?.value();
      let start_shape = model
        .gamma()
        .shape()
        .ok_or_else(|| make_internal_report!("A model with gamma categories has a shape"))?;
      let with_shape = |shape: f64| -> Result<PartitionModel, Report> {
        Ok(model.clone().with_gamma(GammaRates::new(GAMMA_CATEGORIES, shape)?))
      };
      let shape = optimize_gamma_shape(start_shape, |shape| log_lh(&with_shape(shape)?))?;
      let after_shape = log_lh(&with_shape(shape.shape)?)?.value();
      Ok(Gains {
        rate: after_rate - at_final,
        shape: after_shape - at_final,
      })
    }
  }
}
