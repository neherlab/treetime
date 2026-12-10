use crate::branch_lengths::{branch_lengths_or_zero, one_mutation};
use crate::cancel::Cancel;
use crate::gtr::get_gtr::{GtrModel, GtrModelName, JC69Params, log_gtr};
use crate::gtr::partition_model::PartitionModel;
use crate::optimize::partition_rates::scale_rates_to_unit_mean;
use crate::partition::create::Representation;
use crate::partition::resolve::{PartitionLayout, model_alphabet};
use crate::partition::set::{PartitionSet, build_partition_set};
use crate::partition::share::ShareGroup;
use crate::partition::split::{AlignmentInfo, SplitInput};
use crate::progress::LogSink;
use crate::timetree::inference::runner::GRID_POINTS;
use crate::timetree::pipeline::{SequenceLength, TimetreeSequences};
use argmin::core::{CostFunction, Error, Executor, TerminationReason, TerminationStatus};
use argmin::solver::brent::BrentRoot;
use eyre::Report;
use itertools::{Itertools, izip};
use log::debug;
use ndarray::Array1;
use std::sync::Arc;
use treetime_distribution::{Distribution, DistributionFunction};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_grid::{BoundaryBehavior, EdgeCellLaw, GridFn, MaxGridPoints, SoftTailLaw};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::{make_internal_error, make_internal_report, make_report};

const POISSON_MAX_MUTATION_LENGTH: f64 = 0.05;

const MIN_BRANCH_LENGTH_MUTATION_FRACTION: f64 = 1e-3;

const GAUSSIAN_TAIL_OFFSET: f64 = 100.0;

const POISSON_GRID_NEG_LOG_SPAN: f64 = 100.0;

const GRID_END_SOLVE_MAX_ITERS: u64 = 200;

const GRID_POINTS_PER_WIDTH: f64 = 10.0;

pub(crate) fn input_branch_model(
  sequence_length: usize,
  graph: &Graph,
  branch_lengths: &EdgeMap<Option<f64>>,
  sequences: TimetreeSequences,
  representation: Representation,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<InputBranchSetup, Report> {
  let (saturated_difference, fit) = match sequences {
    TimetreeSequences::Length(SequenceLength { model, alphabet, .. }) => {
      let model = if model.is_infer() {
        GtrModel::JC69(JC69Params::default())
      } else {
        model
      };
      let gtr = model.build(model_alphabet(&model, alphabet))?;
      log_gtr(&gtr, model.name(), log)?;
      (saturated_difference(gtr.pi()), None)
    },
    TimetreeSequences::Alignments(input) => {
      let split = input.split()?;
      let model_names = split.model_names();
      let SplitInput {
        alignments,
        partitions,
        share_groups,
      } = split;
      let reconstruction = build_partition_set(
        representation,
        graph,
        partitions,
        &share_groups,
        &branch_lengths_or_zero(branch_lengths),
        cancel,
        log,
      )?;
      let fit = InputModelFit {
        alignments,
        model_names,
        share_groups,
        models: fitted_partitions(&reconstruction)?,
        reconstruction,
      };
      (partitions_saturated_difference(&fit.reconstruction), Some(fit))
    },
  };
  debug!("Input branch lengths: saturated difference = {saturated_difference:.6}");
  Ok(InputBranchSetup {
    model: InputBranchModel::new(sequence_length, saturated_difference),
    fit,
  })
}

pub(crate) struct InputBranchSetup {
  pub model: InputBranchModel,
  pub fit: Option<InputModelFit>,
}

pub(crate) struct InputModelFit {
  pub alignments: Vec<AlignmentInfo>,
  pub model_names: Vec<GtrModelName>,
  pub share_groups: Vec<ShareGroup>,
  pub models: Vec<FittedPartition>,
  pub reconstruction: PartitionSet,
}

fn fitted_partitions(reconstruction: &PartitionSet) -> Result<Vec<FittedPartition>, Report> {
  let mut fitted = izip!(reconstruction.layouts(), reconstruction.iter())
    .map(|(layout, partition)| {
      (
        partition.length(),
        FittedPartition {
          layout: layout.into_owned(),
          model: partition.model().clone(),
        },
      )
    })
    .collect_vec();
  if fitted.len() > 1 {
    scale_rates_to_unit_mean(
      &mut fitted
        .iter_mut()
        .map(|(length, FittedPartition { model, .. })| (*length, model.gtr_mut()))
        .collect_vec(),
    )?;
  }
  Ok(fitted.into_iter().map(|(_, partition)| partition).collect())
}

pub(crate) struct FittedPartition {
  pub layout: PartitionLayout,
  pub model: PartitionModel,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct InputBranchModel {
  one_mutation: f64,
  saturated_difference: f64,
}

impl InputBranchModel {
  pub(crate) fn new(sequence_length: usize, saturated_difference: f64) -> Self {
    Self {
      one_mutation: one_mutation(sequence_length),
      saturated_difference,
    }
  }

  pub(crate) fn likelihood(self, mutation_length: f64) -> InputBranchLikelihood {
    let Self {
      one_mutation,
      saturated_difference,
    } = self;
    if mutation_length < POISSON_MAX_MUTATION_LENGTH {
      return InputBranchLikelihood::Poisson {
        mutation_length,
        one_mutation,
      };
    }
    let corrected_length = mutation_length + one_mutation;
    let growth = (corrected_length / saturated_difference).exp();
    let variance =
      saturated_difference * (growth - 1.0) * (growth - saturated_difference * (growth - 1.0)) * one_mutation;
    let tail_scale = (variance + MIN_BRANCH_LENGTH_MUTATION_FRACTION * one_mutation).sqrt();
    InputBranchLikelihood::Gaussian {
      mutation_length,
      variance,
      tail_scale,
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum InputBranchLikelihood {
  Poisson {
    mutation_length: f64,
    one_mutation: f64,
  },
  Gaussian {
    mutation_length: f64,
    variance: f64,
    tail_scale: f64,
  },
}

impl InputBranchLikelihood {
  pub(crate) fn neg_log_lh(self, branch_length: f64) -> f64 {
    match self {
      Self::Poisson {
        mutation_length,
        one_mutation,
      } => {
        let offset = MIN_BRANCH_LENGTH_MUTATION_FRACTION * one_mutation;
        (branch_length - mutation_length * (branch_length + offset).ln()) / one_mutation
      },
      Self::Gaussian {
        mutation_length,
        variance,
        tail_scale,
      } => {
        let deviation = mutation_length - branch_length;
        f64::min(
          0.5 * deviation * deviation / variance,
          GAUSSIAN_TAIL_OFFSET + deviation.abs() / tail_scale,
        )
      },
    }
  }

  pub(crate) fn distribution(self, branch_rate: f64, max_points: MaxGridPoints) -> Result<Arc<Distribution>, Report> {
    self.distribution_with_points_per_width(branch_rate, GRID_POINTS_PER_WIDTH, max_points)
  }

  pub(crate) fn distribution_with_points_per_width(
    self,
    branch_rate: f64,
    points_per_width: f64,
    max_points: MaxGridPoints,
  ) -> Result<Arc<Distribution>, Report> {
    debug_assert!(branch_rate > 0.0, "branch_rate must be positive, got {branch_rate:.6e}");
    let max_branch_length = self.grid_end()?;
    let time_range = (0.0, max_branch_length / branch_rate);
    let dx = self.width() / points_per_width;
    let n_points = max_points
      .point_count((max_branch_length / dx).ceil() + 1.0, time_range, dx / branch_rate)?
      .max(GRID_POINTS);

    let neg_log_lh =
      Array1::linspace(0.0, max_branch_length, n_points).mapv(|branch_length| self.neg_log_lh(branch_length));
    let peak = neg_log_lh.fold(f64::INFINITY, |min, &value| min.min(value));
    let f = GridFn::from_range_values(time_range, neg_log_lh.mapv(|value| value - peak))?;

    let right_tail = SoftTailLaw {
      slope: self.slope(max_branch_length) * branch_rate,
    };
    let distribution_fn = DistributionFunction::from_grid_fn(f)
      .with_left_extrap(self.start(branch_rate))
      .with_right_extrap(BoundaryBehavior::Linear(right_tail));
    Ok(Arc::new(Distribution::Function(distribution_fn)))
  }

  fn start(self, branch_rate: f64) -> BoundaryBehavior {
    match self {
      Self::Poisson {
        mutation_length,
        one_mutation,
      } => BoundaryBehavior::HardEdgeCell(EdgeCellLaw {
        t_edge: 0.0,
        offset: MIN_BRANCH_LENGTH_MUTATION_FRACTION * one_mutation / branch_rate,
        b: mutation_length / one_mutation,
      }),
      Self::Gaussian { .. } => BoundaryBehavior::Hard,
    }
  }

  fn grid_end(self) -> Result<f64, Report> {
    match self {
      Self::Poisson {
        mutation_length,
        one_mutation,
      } => {
        let peak = self.peak();
        let upper = peak + 2.0 * (mutation_length + POISSON_GRID_NEG_LOG_SPAN * one_mutation);
        let level = PoissonLevel {
          likelihood: self,
          level: self.neg_log_lh(peak) + POISSON_GRID_NEG_LOG_SPAN,
        };
        let result = Executor::new(level, BrentRoot::new(peak, upper, 0.0))
          .configure(|cfg| cfg.max_iters(GRID_END_SOLVE_MAX_ITERS))
          .run()
          .map_err(|e| make_report!("Grid end of the input branch-length likelihood not found: {e}"))?;
        let status = &result.state.termination_status;
        if *status != TerminationStatus::Terminated(TerminationReason::SolverConverged) {
          return make_internal_error!(
            "Grid end solve of the input branch-length likelihood over [{peak}, {upper}] did not converge: {status:?}"
          );
        }
        result.state.best_param.ok_or_else(|| {
          make_internal_report!("Grid end solve of the input branch-length likelihood returned no length")
        })
      },
      Self::Gaussian {
        mutation_length,
        variance,
        tail_scale,
      } => {
        let inverse_scale = tail_scale.recip();
        let transition =
          variance * (inverse_scale + (inverse_scale * inverse_scale + 2.0 * GAUSSIAN_TAIL_OFFSET / variance).sqrt());
        Ok(mutation_length + transition)
      },
    }
  }

  fn slope(self, branch_length: f64) -> f64 {
    match self {
      Self::Poisson {
        mutation_length,
        one_mutation,
      } => {
        let offset = MIN_BRANCH_LENGTH_MUTATION_FRACTION * one_mutation;
        (1.0 - mutation_length / (branch_length + offset)) / one_mutation
      },
      Self::Gaussian { tail_scale, .. } => tail_scale.recip(),
    }
  }

  fn peak(self) -> f64 {
    match self {
      Self::Poisson {
        mutation_length,
        one_mutation,
      } => (mutation_length - MIN_BRANCH_LENGTH_MUTATION_FRACTION * one_mutation).max(0.0),
      Self::Gaussian { mutation_length, .. } => mutation_length.max(0.0),
    }
  }

  fn width(self) -> f64 {
    match self {
      Self::Poisson {
        mutation_length,
        one_mutation,
      } => (mutation_length.max(one_mutation) * one_mutation).sqrt(),
      Self::Gaussian { variance, .. } => variance.sqrt(),
    }
  }
}

struct PoissonLevel {
  likelihood: InputBranchLikelihood,
  level: f64,
}

impl CostFunction for PoissonLevel {
  type Param = f64;
  type Output = f64;

  fn cost(&self, branch_length: &f64) -> Result<f64, Error> {
    Ok(self.likelihood.neg_log_lh(*branch_length) - self.level)
  }
}

fn partitions_saturated_difference(partitions: &PartitionSet) -> f64 {
  let total_sites: f64 = partitions
    .iter()
    .map(|partition| partition.length().to_f64_exact())
    .sum();
  let weighted: f64 = partitions
    .iter()
    .map(|partition| partition.length().to_f64_exact() * saturated_difference(partition.gtr().pi()))
    .sum();
  weighted / total_sites
}

pub(crate) fn saturated_difference(pi: &Array1<f64>) -> f64 {
  1.0 - pi.dot(pi)
}
