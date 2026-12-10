use crate::cancel::Cancel;
use crate::partition::marginal::reconstruction::ReconstructionRef;
use crate::partition::set::PartitionSet;
use crate::progress::LogSink;
use crate::{make_internal_error, make_internal_report, progress_info, progress_warn};
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_utils::cast::ToF64Exact;

const DIFFERENCE_STEP: f64 = 1e-4;
const MAX_RELATIVE_STEP: f64 = 0.5;
const CURVATURE_FLOOR: f64 = 1e-12;
const SUFFICIENT_INCREASE: f64 = 1e-4;
const GAIN_TOLERANCE: f64 = 1e-9;
const GAIN_WARNING: f64 = 1e-3;
const MAX_ITERATIONS: usize = 100;
const MAX_HALVINGS: usize = 50;

pub(crate) fn fit_rates_at_unit_mean(
  graph: &Graph,
  mut partitions: PartitionSet,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let fit = RateProblem::new(&partitions, graph, branch_lengths, cancel)?
    .solve()
    .wrap_err("When fitting the relative rates of the partitions under a site-weighted mean of 1")?;
  if fit.gain > GAIN_WARNING {
    progress_warn!(
      log,
      "Model update: the search of the relative rates stopped after {} iterations, {:.3e} nats below the maximum that its last Newton step predicts",
      fit.iterations,
      fit.gain
    );
  }
  partitions.set_rates(&fit.rates)?;
  progress_info!(
    log,
    "Model update: relative rates {} at the maximum under a site-weighted mean of 1 (multiplier {:.6e} per site, {} Newton iterations)",
    fit.rates.iter().map(|rate| format!("{rate:.6}")).join(", "),
    fit.multiplier,
    fit.iterations
  );
  Ok(partitions)
}

struct RateFit {
  rates: Vec<f64>,
  multiplier: f64,
  gain: f64,
  iterations: usize,
}

struct RateProblem<'a> {
  partitions: Vec<ReconstructionRef<'a>>,
  sites: Vec<f64>,
  total_sites: f64,
  graph: &'a Graph,
  branch_lengths: &'a EdgeMap<f64>,
  cancel: &'a dyn Cancel,
}

impl<'a> RateProblem<'a> {
  fn new(
    partitions: &'a PartitionSet,
    graph: &'a Graph,
    branch_lengths: &'a EdgeMap<f64>,
    cancel: &'a dyn Cancel,
  ) -> Result<Self, Report> {
    let partitions = partitions.iter().collect_vec();
    let sites = partitions
      .iter()
      .map(|partition| partition.length().to_f64_exact())
      .collect_vec();
    let total_sites: f64 = sites.iter().sum();
    if sites.iter().any(|&sites| sites <= 0.0) {
      return make_internal_error!("Every partition of a rate fit needs at least one site");
    }
    Ok(Self {
      partitions,
      sites,
      total_sites,
      graph,
      branch_lengths,
      cancel,
    })
  }

  fn solve(&self) -> Result<RateFit, Report> {
    let starts = self
      .partitions
      .iter()
      .map(|partition| partition.gtr().mu())
      .collect_vec();
    let mut point = self.point_at(self.on_constraint(&starts)?)?;
    let mut last = None;
    for iteration in 1..=MAX_ITERATIONS {
      let step = newton_step(&self.sites, &self.slopes_at(&point)?);
      let next = self.line_search(&point, &step)?;
      let stop = step.gain <= GAIN_TOLERANCE || next.is_none();
      if let Some(next) = next {
        point = next;
      }
      last = Some((step, iteration));
      if stop {
        break;
      }
    }
    let (step, iterations) = last.ok_or_else(|| make_internal_report!("The rate search ran no iteration"))?;
    Ok(RateFit {
      rates: self.on_constraint(&point.rates)?,
      multiplier: step.multiplier,
      gain: step.gain,
      iterations,
    })
  }

  fn on_constraint(&self, rates: &[f64]) -> Result<Vec<f64>, Report> {
    let mean = izip!(&self.sites, rates).map(|(sites, rate)| sites * rate).sum::<f64>() / self.total_sites;
    if !(mean.is_finite() && mean > 0.0) {
      return make_internal_error!("The relative rates {rates:?} have the site-weighted mean {mean}");
    }
    Ok(rates.iter().map(|rate| rate / mean).collect())
  }

  fn point_at(&self, rates: Vec<f64>) -> Result<Point, Report> {
    let log_lhs = izip!(&self.partitions, &rates)
      .map(|(&partition, &rate)| self.log_lh(partition, rate))
      .collect::<Result<Vec<_>, Report>>()?;
    Ok(Point {
      total: log_lhs.iter().sum(),
      rates,
      log_lhs,
    })
  }

  fn slopes_at(&self, point: &Point) -> Result<Vec<Slope>, Report> {
    izip!(&self.partitions, &point.rates, &point.log_lhs)
      .map(|(&partition, &rate, &log_lh)| {
        let step = DIFFERENCE_STEP * rate;
        let up = self.log_lh(partition, rate + step)?;
        let down = self.log_lh(partition, rate - step)?;
        let slope = Slope {
          first: (up - down) / (2.0 * step),
          second: (up - 2.0 * log_lh + down) / (step * step),
        };
        if !(slope.first.is_finite() && slope.second.is_finite()) {
          return make_internal_error!(
            "The log-likelihood of a partition has no finite derivatives at the relative rate {rate}: {slope:?}"
          );
        }
        Ok(slope)
      })
      .collect()
  }

  fn line_search(&self, point: &Point, step: &Step) -> Result<Option<Point>, Report> {
    let mut fraction = largest_fraction(&point.rates, &step.direction);
    for _ in 0..MAX_HALVINGS {
      let rates = izip!(&point.rates, &step.direction)
        .map(|(rate, change)| rate + fraction * change)
        .collect_vec();
      let trial = self.point_at(rates)?;
      if trial.total >= point.total + SUFFICIENT_INCREASE * fraction * step.slope {
        return Ok(Some(trial));
      }
      fraction /= 2.0;
    }
    Ok(None)
  }

  fn log_lh(&self, partition: ReconstructionRef<'_>, rate: f64) -> Result<f64, Report> {
    Ok(
      partition
        .rate_log_lh(rate, self.graph, self.branch_lengths, self.cancel)?
        .value(),
    )
  }
}

struct Point {
  rates: Vec<f64>,
  log_lhs: Vec<f64>,
  total: f64,
}

fn newton_step(sites: &[f64], slopes: &[Slope]) -> Step {
  let curvatures = if concave_on_the_constraint(sites, slopes) {
    slopes.iter().map(|slope| -slope.second).collect_vec()
  } else {
    let floor = CURVATURE_FLOOR * slopes.iter().map(|slope| slope.second.abs()).fold(0.0, f64::max);
    if !floor.is_normal() {
      return Step::none(sites.len());
    }
    slopes.iter().map(|slope| slope.second.abs().max(floor)).collect_vec()
  };
  let weighted_slopes: f64 = izip!(sites, slopes, &curvatures)
    .map(|(sites, slope, curvature)| sites * slope.first / curvature)
    .sum();
  let weighted_sites: f64 = izip!(sites, &curvatures)
    .map(|(sites, curvature)| sites * sites / curvature)
    .sum();
  let multiplier = weighted_slopes / weighted_sites;
  let direction = izip!(sites, slopes, &curvatures)
    .map(|(sites, slope, curvature)| (slope.first - multiplier * sites) / curvature)
    .collect_vec();
  let slope: f64 = izip!(slopes, &direction)
    .map(|(slope, change)| slope.first * change)
    .sum();
  Step {
    direction,
    multiplier,
    slope,
    gain: slope / 2.0,
  }
}

fn concave_on_the_constraint(sites: &[f64], slopes: &[Slope]) -> bool {
  if !slopes.iter().all(|slope| slope.second.is_normal()) {
    return false;
  }
  match slopes.iter().filter(|slope| slope.second > 0.0).count() {
    0 => true,
    1 => {
      izip!(sites, slopes)
        .map(|(sites, slope)| sites * sites / slope.second)
        .sum::<f64>()
        > 0.0
    },
    _ => false,
  }
}

fn largest_fraction(rates: &[f64], direction: &[f64]) -> f64 {
  izip!(rates, direction)
    .filter(|&(_, change)| change.abs() > 0.0)
    .map(|(rate, change)| MAX_RELATIVE_STEP * rate / change.abs())
    .fold(1.0, f64::min)
}

#[derive(Clone, Copy, Debug)]
struct Slope {
  first: f64,
  second: f64,
}

#[derive(Clone, Debug)]
struct Step {
  direction: Vec<f64>,
  multiplier: f64,
  slope: f64,
  gain: f64,
}

impl Step {
  fn none(partitions: usize) -> Self {
    Self {
      direction: vec![0.0; partitions],
      multiplier: 0.0,
      slope: 0.0,
      gain: 0.0,
    }
  }
}

#[cfg(test)]
mod tests {
  use super::{Slope, newton_step};
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[test]
  fn test_newton_step_ascends_along_the_constraint_where_two_log_likelihoods_are_convex() {
    let sites = [100.0, 200.0, 300.0];
    let slopes = [
      Slope {
        first: -2.0,
        second: 40.0,
      },
      Slope {
        first: 3.0,
        second: 10.0,
      },
      Slope {
        first: -1.0,
        second: -500.0,
      },
    ];

    let step = newton_step(&sites, &slopes);

    let change_of_the_weighted_sum: f64 = sites
      .iter()
      .zip(&step.direction)
      .map(|(sites, change)| sites * change)
      .sum();
    pretty_assert_abs_diff_eq!(0.0, change_of_the_weighted_sum, epsilon = 1e-9);
    assert!(step.slope > 0.0, "the step descends: {step:?}");
  }
}
