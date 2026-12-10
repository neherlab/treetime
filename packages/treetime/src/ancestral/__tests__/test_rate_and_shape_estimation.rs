#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{GtrModel, JC69Params};
  use crate::gtr::shared_params::SharedParams;
  use crate::partition::create::Representation;
  use eyre::Report;
  use helpers::{Case, Columns, estimate, gains_of_one_more_step, no_change_on_a_star};
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::{pretty_assert_abs_diff_eq, pretty_assert_relative_eq, pretty_assert_ulps_eq};

  #[rstest]
  #[case::sparse(Representation::Sparse)]
  #[case::dense(Representation::Dense)]
  #[trace]
  fn test_rate_and_shape_estimation_ends_at_a_joint_optimum_of_rate_and_shape(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let estimated = estimate(&Case::flu20(
      representation,
      &[(GtrModel::Infer, Columns::All)],
      SharedParams::default(),
    )?)?;

    let gains = gains_of_one_more_step(&estimated, &[0])?;
    let rounds = estimated.rounds("Partition 1")?;

    assert!(
      gains.rates[0] <= 1e-3 && gains.shape <= 1e-3,
      "one more rate or gamma shape step raises the mixture log likelihood by more than 1e-3: {gains:?}"
    );
    assert!(
      rounds > 1,
      "the case must need more than one round to test the joint estimate, but it took {rounds}"
    );
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_estimation_keeps_a_given_rate_next_to_an_estimated_one() -> Result<(), Report> {
    let given = GtrModel::JC69(JC69Params {
      mu: Some(2.0),
      ..JC69Params::default()
    });
    let estimated = estimate(&Case::flu20(
      Representation::Dense,
      &[(given, Columns::All), (GtrModel::Infer, Columns::All)],
      SharedParams::default(),
    )?)?;

    let gains = gains_of_one_more_step(&estimated, &[1])?;

    pretty_assert_ulps_eq!(2.0, estimated.reconstructions[0].model().gtr().mu(), max_ulps = 0);
    assert!(
      gains.rates[0] <= 1e-3,
      "one more rate step raises the mixture log likelihood of the estimated partition by more than 1e-3: {gains:?}"
    );
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_estimation_gives_partitions_that_share_the_shape_a_joint_optimum() -> Result<(), Report> {
    let estimated = estimate(&Case::flu20(
      Representation::Dense,
      &[
        (GtrModel::Infer, Columns::FirstTwoOfThree),
        (GtrModel::Infer, Columns::ThirdOfThree),
      ],
      SharedParams {
        gamma_shape: true,
        ..SharedParams::default()
      },
    )?)?;

    let shapes = estimated
      .reconstructions
      .iter()
      .map(|reconstruction| reconstruction.model().gamma().shape())
      .collect_vec();
    let gains = gains_of_one_more_step(&estimated, &[0, 1])?;

    assert_eq!(shapes[0], shapes[1]);
    assert!(
      gains.rates.iter().all(|&gain| gain <= 1e-3) && gains.shape <= 1e-3,
      "one more rate step of a partition or gamma shape step of the group raises the group's mixture log likelihood \
       by more than 1e-3: {gains:?}"
    );
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_estimation_estimates_partitions_with_their_own_shape_as_if_each_ran_alone()
  -> Result<(), Report> {
    let columns = [Columns::FirstTwoOfThree, Columns::ThirdOfThree];
    let together = estimate(&Case::flu20(
      Representation::Dense,
      &columns.map(|columns| (GtrModel::Infer, columns)),
      SharedParams::default(),
    )?)?;

    let alone = columns
      .iter()
      .map(|&columns| {
        estimate(&Case::flu20(
          Representation::Dense,
          &[(GtrModel::Infer, columns)],
          SharedParams::default(),
        )?)?
        .rates_and_shapes()
      })
      .collect::<Result<Vec<_>, Report>>()?
      .concat();

    let together = together.rates_and_shapes()?;
    pretty_assert_relative_eq!(alone[..], together[..], max_relative = 1e-9);
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_estimation_keeps_a_rate_at_the_range_end_of_the_estimate_start() -> Result<(), Report> {
    let lower_bound_of_the_rate_range = 1e-20_f64;

    let estimated = estimate(&no_change_on_a_star()?)?;

    pretty_assert_abs_diff_eq!(
      lower_bound_of_the_rate_range.ln(),
      estimated.reconstructions[0].model().gtr().mu().ln(),
      epsilon = 1e-12
    );
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::ancestral::rates::estimate_rates_and_shapes;
    use crate::branch_lengths::branch_lengths_or_zero;
    use crate::cancel::NoopCancel;
    use crate::gtr::gamma::GammaRates;
    use crate::gtr::gamma_shape::optimize_gamma_shape;
    use crate::gtr::get_gtr::{GtrModel, JC69Params};
    use crate::gtr::partition_model::PartitionModel;
    use crate::gtr::refinement::{RateRangeEdge, estimate_mixture_rate};
    use crate::gtr::shared_params::SharedParams;
    use crate::partition::create::{PartitionInput, Representation, build_marginal_partitions};
    use crate::partition::marginal::reconstruction::MarginalReconstruction;
    use crate::partition::rate_rule::RateRule;
    use crate::partition::share::{ShareGroup, ShareReason};
    use crate::progress::{LogLevel, NoopProgress};
    use crate::test_utils::{RecordingLog, TestDataset, leaf_seq_inputs};
    use eyre::Report;
    use itertools::{Itertools, izip};
    use std::num::NonZeroUsize;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::EdgeMap;
    use treetime_graph::scope::Inheritance;
    use treetime_io::fasta::fasta_read;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::{AlignmentRecord, LogLh};
    use treetime_utils::make_internal_report;

    const GAMMA_CATEGORIES: NonZeroUsize = NonZeroUsize::new(4).unwrap();

    const ROUNDS_MESSAGE: &str = ": substitution rates and gamma shape estimated together in ";

    #[derive(Clone, Copy, Debug)]
    pub(super) enum Columns {
      All,
      FirstTwoOfThree,
      ThirdOfThree,
    }

    impl Columns {
      fn keeps(self, column: usize) -> bool {
        match self {
          Self::All => true,
          Self::FirstTwoOfThree => column % 3 != 2,
          Self::ThirdOfThree => column % 3 == 2,
        }
      }
    }

    pub(super) struct Case {
      newick: String,
      partitions: Vec<(GtrModel, Vec<AlignmentRecord>)>,
      representation: Representation,
      shared: SharedParams,
    }

    impl Case {
      pub(super) fn flu20(
        representation: Representation,
        partitions: &[(GtrModel, Columns)],
        shared: SharedParams,
      ) -> Result<Self, Report> {
        let dataset = TestDataset::Flu20;
        let records = dataset.alignment()?;
        Ok(Self {
          newick: dataset.tree().to_owned(),
          partitions: partitions
            .iter()
            .map(|(model, columns)| (model.clone(), select_columns(&records, *columns)))
            .collect(),
          representation,
          shared,
        })
      }
    }

    pub(super) fn no_change_on_a_star() -> Result<Case, Report> {
      let alphabet = Alphabet::default();
      let a = "ACGT".chars().cycle().take(40).collect::<String>();
      let records = fasta_read(format!(">A\n{a}\n>B\n{a}\n").as_bytes(), &alphabet)?
        .into_iter()
        .map(AlignmentRecord::from)
        .collect_vec();
      Ok(Case {
        newick: "(A:0.1,B:0.1)root;".to_owned(),
        partitions: vec![(GtrModel::JC69(JC69Params::default()), records)],
        representation: Representation::Dense,
        shared: SharedParams::default(),
      })
    }

    pub(super) struct Estimated {
      graph: Graph,
      branch_lengths: EdgeMap<f64>,
      pub(super) reconstructions: Vec<MarginalReconstruction>,
      info: Vec<String>,
    }

    impl Estimated {
      pub(super) fn rounds(&self, labels: &str) -> Result<usize, Report> {
        let prefix = format!("{labels}{ROUNDS_MESSAGE}");
        let rounds = self
          .info
          .iter()
          .find_map(|message| message.strip_prefix(&prefix))
          .and_then(|rest| rest.split_once(' '))
          .ok_or_else(|| make_internal_report!("The estimate logs no round count: {:?}", self.info))?
          .0;
        Ok(rounds.parse()?)
      }

      pub(super) fn rates_and_shapes(&self) -> Result<Vec<f64>, Report> {
        self
          .reconstructions
          .iter()
          .flat_map(|reconstruction| {
            let model = reconstruction.model();
            [
              Ok(model.gtr().mu()),
              model
                .gamma()
                .shape()
                .ok_or_else(|| make_internal_report!("A model with gamma categories has a shape")),
            ]
          })
          .collect()
      }
    }

    #[derive(Clone, Debug)]
    pub(super) struct Gains {
      pub(super) rates: Vec<f64>,
      pub(super) shape: f64,
    }

    pub(super) fn estimate(case: &Case) -> Result<Estimated, Report> {
      let alphabet = Alphabet::default();
      let parse = nwk_read(case.newick.as_bytes())?;
      let branch_lengths = branch_lengths_or_zero(&parse.branch_lengths);
      let inputs = case
        .partitions
        .iter()
        .map(|(model, records)| PartitionInput {
          model,
          rate: RateRule::Estimated,
          gamma_categories: GAMMA_CATEGORIES,
          inheritance: Inheritance::ALL,
          alphabet: alphabet.clone(),
          nodes: leaf_seq_inputs(&parse.graph, &parse.names, records.clone()),
        })
        .collect_vec();
      let share_groups = if case.shared.is_empty() {
        vec![]
      } else {
        vec![ShareGroup {
          members: (0..case.partitions.len()).collect(),
          params: case.shared,
          reason: ShareReason::Given { group: 1 },
        }]
      };
      let reconstructions = build_marginal_partitions(
        case.representation,
        inputs,
        &share_groups,
        &parse.graph,
        &branch_lengths,
        &NoopCancel,
        &NoopProgress,
      )?;
      let estimated = case
        .partitions
        .iter()
        .map(|(model, _)| RateRule::Estimated.estimates(model))
        .collect_vec();
      let labels = (1..=case.partitions.len())
        .map(|number| format!("Partition {number}"))
        .collect_vec();
      let log = RecordingLog::default();
      let reconstructions = estimate_rates_and_shapes(
        reconstructions,
        &estimated,
        &labels,
        &parse.graph,
        &branch_lengths,
        &NoopCancel,
        &log,
      )?;
      Ok(Estimated {
        graph: parse.graph,
        branch_lengths,
        reconstructions,
        info: log.messages(LogLevel::Info),
      })
    }

    pub(super) fn gains_of_one_more_step(estimated: &Estimated, group: &[usize]) -> Result<Gains, Report> {
      let views = group
        .iter()
        .map(|&index| estimated.reconstructions[index].view())
        .collect_vec();
      let log_lh = |member: usize, candidate: &PartitionModel| {
        views[member].mixture_log_lh(candidate, &estimated.graph, &estimated.branch_lengths, &NoopCancel)
      };
      let models = views.iter().map(|view| view.model().clone()).collect_vec();
      let at_final = izip!(0.., &models)
        .map(|(member, model)| log_lh(member, model))
        .collect::<Result<Vec<_>, Report>>()?;
      let rates = izip!(0.., &models, &at_final)
        .map(|(member, model, &at_final)| {
          let center = model.gtr().mu();
          let rate = estimate_mixture_rate(
            model,
            |candidate| log_lh(member, candidate),
            RateRangeEdge::Expand { center },
            &NoopProgress,
          )?;
          Ok(log_lh(member, &model.clone().with_mu(rate.mu)?)? - at_final)
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let start_shape = models[0]
        .gamma()
        .shape()
        .ok_or_else(|| make_internal_report!("A model with gamma categories has a shape"))?;
      let shape = optimize_gamma_shape(start_shape, None, |shape| {
        izip!(0.., &models)
          .map(|(member, model)| {
            log_lh(
              member,
              &model
                .clone()
                .with_gamma(GammaRates::new(GAMMA_CATEGORIES.get(), shape)?),
            )
          })
          .collect()
      })?;
      Ok(Gains {
        rates,
        shape: shape.log_lhs.iter().copied().sum::<LogLh>() - at_final.iter().copied().sum::<LogLh>(),
      })
    }

    fn select_columns(records: &[AlignmentRecord], columns: Columns) -> Vec<AlignmentRecord> {
      records
        .iter()
        .map(|record| AlignmentRecord {
          name: record.name.clone(),
          seq: izip!(0.., record.seq.iter())
            .filter(|(column, _)| columns.keeps(*column))
            .map(|(_, &state)| state)
            .collect(),
        })
        .collect()
    }
  }
}
