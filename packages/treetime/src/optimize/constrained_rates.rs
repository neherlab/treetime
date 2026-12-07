use crate::gtr::expanding_bracket::{SearchRange, minimize_with_expanding_bracket};
use crate::gtr::refinement::ln_rate_range;
use crate::partition::marginal::reconstruction::ReconstructionRef;
use crate::partition::set::PartitionSet;
use crate::progress::LogSink;
use crate::{make_internal_error, make_internal_report, make_report, progress_info, progress_warn};
use argmin::core::{CostFunction, Error, Executor, State};
use argmin::solver::brent::BrentRoot;
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use ordered_float::OrderedFloat;
use std::cell::RefCell;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_utils::cast::ToF64Exact;

const RATE_SEARCH_STEP: f64 = 0.05;
const RATE_SEARCH_ABS_TOL: f64 = 1e-8;
const MEAN_TOLERANCE: f64 = 1e-7;
const MEAN_WARNING: f64 = 1e-4;
const MULTIPLIER_REL_TOL: f64 = 1e-8;
const MAX_ROOT_ITERATIONS: u64 = 10;
const MAX_BRACKET_EXPANSIONS: usize = 40;

pub(crate) fn fit_rates_at_unit_mean(
  graph: &Graph,
  mut partitions: PartitionSet,
  branch_lengths: &EdgeMap<f64>,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let fit = RateProblem::new(&partitions, graph, branch_lengths)?
    .solve()
    .wrap_err("When fitting the relative rates of the partitions under a site-weighted mean of 1")?;
  if fit.excess.abs() > MEAN_WARNING {
    progress_warn!(
      log,
      "Model update: the search of the relative rates stopped with a site-weighted mean of {:.9} before the division to 1",
      1.0 + fit.excess
    );
  }
  partitions.set_rates(&fit.rates)?;
  progress_info!(
    log,
    "Model update: relative rates {} at the maximum under a site-weighted mean of 1 (multiplier {:.6e} per site, site-weighted mean {:.6} of the unconstrained fit)",
    fit.rates.iter().map(|rate| format!("{rate:.6}")).join(", "),
    fit.multiplier,
    fit.free_mean
  );
  Ok(partitions)
}

struct RateFit {
  rates: Vec<f64>,
  multiplier: f64,
  excess: f64,
  free_mean: f64,
}

struct RateProblem<'a> {
  partitions: Vec<ReconstructionRef<'a>>,
  sites: Vec<f64>,
  total_sites: f64,
  graph: &'a Graph,
  branch_lengths: &'a EdgeMap<f64>,
}

impl<'a> RateProblem<'a> {
  fn new(partitions: &'a PartitionSet, graph: &'a Graph, branch_lengths: &'a EdgeMap<f64>) -> Result<Self, Report> {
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
    })
  }

  fn solve(&self) -> Result<RateFit, Report> {
    let starts = self
      .partitions
      .iter()
      .map(|partition| partition.gtr().mu())
      .collect_vec();
    let search = MultiplierSearch::new(self, starts);
    let free_excess = search.excess_at(0.0)?;
    let free_mean = 1.0 + free_excess;
    if free_excess.abs() > MEAN_TOLERANCE {
      let (lower, upper) = search.bracket(free_excess)?;
      search.find_root(lower, upper)?;
    }
    let best = search.into_best()?;
    Ok(RateFit {
      rates: best.rates.iter().map(|rate| rate / (1.0 + best.excess)).collect(),
      multiplier: best.multiplier,
      excess: best.excess,
      free_mean,
    })
  }

  fn rates_at(&self, multiplier: f64, starts: &[f64]) -> Result<Vec<f64>, Report> {
    izip!(&self.partitions, &self.sites, starts)
      .map(|(&partition, &sites, &start)| self.rate_at(partition, sites, multiplier, start))
      .collect()
  }

  fn rate_at(&self, partition: ReconstructionRef<'_>, sites: f64, multiplier: f64, start: f64) -> Result<f64, Report> {
    let full = ln_rate_range(start);
    let upper = if multiplier < 0.0 {
      full.upper.min((self.total_sites / sites).ln())
    } else {
      full.upper
    };
    let range = SearchRange {
      upper,
      step: RATE_SEARCH_STEP,
      abs_tol: RATE_SEARCH_ABS_TOL,
      ..full
    };
    let minimum = minimize_with_expanding_bracket(&range, start.ln(), None, |ln_rate| {
      let rate = ln_rate.exp();
      Ok(multiplier * sites * rate - partition.rate_log_lh(rate, self.graph, self.branch_lengths)?.value())
    })?;
    Ok(minimum.x.exp())
  }

  fn excess(&self, rates: &[f64]) -> f64 {
    let weighted: f64 = izip!(&self.sites, rates).map(|(sites, rate)| sites * rate).sum();
    weighted / self.total_sites - 1.0
  }

  fn exposure(&self) -> f64 {
    self.branch_lengths.values().sum()
  }
}

struct MultiplierSearch<'p, 'a> {
  problem: &'p RateProblem<'a>,
  evaluations: RefCell<Vec<Evaluation>>,
  error: RefCell<Option<Report>>,
}

#[derive(Clone, Debug)]
struct Evaluation {
  multiplier: f64,
  rates: Vec<f64>,
  excess: f64,
}

impl<'p, 'a> MultiplierSearch<'p, 'a> {
  fn new(problem: &'p RateProblem<'a>, starts: Vec<f64>) -> Self {
    let start = Evaluation {
      multiplier: f64::NAN,
      excess: problem.excess(&starts),
      rates: starts,
    };
    Self {
      problem,
      evaluations: RefCell::new(vec![start]),
      error: RefCell::new(None),
    }
  }

  fn excess_at(&self, multiplier: f64) -> Result<f64, Report> {
    if let Some(known) = self
      .evaluations
      .borrow()
      .iter()
      .find(|evaluation| evaluation.multiplier.to_bits() == multiplier.to_bits())
    {
      return Ok(known.excess);
    }
    let starts = {
      let evaluations = self.evaluations.borrow();
      evaluations
        .iter()
        .find(|evaluation| evaluation.multiplier.to_bits() == 0.0_f64.to_bits())
        .or_else(|| evaluations.first())
        .map(|evaluation| evaluation.rates.clone())
        .ok_or_else(|| make_report!("The rate search has no starting rates"))?
    };
    let rates = self.problem.rates_at(multiplier, &starts)?;
    let excess = self.problem.excess(&rates);
    self.evaluations.borrow_mut().push(Evaluation {
      multiplier,
      rates,
      excess,
    });
    Ok(excess)
  }

  fn bracket(&self, free_excess: f64) -> Result<(f64, f64), Report> {
    let guess = self.problem.exposure() * free_excess;
    if !guess.is_normal() {
      return make_internal_error!(
        "The rate fit needs a positive total branch length, but the multiplier guess is {guess} for a site-weighted mean of {}",
        1.0 + free_excess
      );
    }
    let (mut inner, mut outer) = (0.0, guess);
    for _ in 0..MAX_BRACKET_EXPANSIONS {
      if self.excess_at(outer)? * free_excess <= 0.0 {
        return Ok((inner, outer));
      }
      (inner, outer) = (outer, 2.0 * outer);
    }
    Err(make_report!(
      "No multiplier up to {outer:.6e} per site brings the site-weighted mean of the rates from {:.6} to 1",
      1.0 + free_excess
    ))
  }

  fn find_root(&self, lower: f64, upper: f64) -> Result<(), Report> {
    let tol = MULTIPLIER_REL_TOL * lower.abs().max(upper.abs());
    let result = Executor::new(self, BrentRoot::new(lower, upper, tol))
      .configure(|state| state.max_iters(MAX_ROOT_ITERATIONS).target_cost(MEAN_TOLERANCE))
      .run();
    if let Some(error) = self.error.borrow_mut().take() {
      return Err(error);
    }
    let result = result.map_err(|error| make_report!("The root search of the multiplier failed: {error}"))?;
    if result.state().get_best_param().is_none() {
      return make_internal_error!("The root search of the multiplier finished without a best multiplier");
    }
    Ok(())
  }

  fn into_best(self) -> Result<Evaluation, Report> {
    self
      .evaluations
      .into_inner()
      .into_iter()
      .skip(1)
      .min_by_key(|evaluation| OrderedFloat(evaluation.excess.abs()))
      .ok_or_else(|| make_internal_report!("The rate search evaluated no multiplier"))
  }
}

impl CostFunction for &MultiplierSearch<'_, '_> {
  type Param = f64;
  type Output = f64;

  fn cost(&self, multiplier: &Self::Param) -> Result<Self::Output, Error> {
    self.excess_at(*multiplier).map_err(|report| {
      let message = format!("{report:#}");
      self.error.borrow_mut().get_or_insert(report);
      Error::msg(message)
    })
  }
}
