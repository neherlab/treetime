use crate::cancel::Cancel;
use crate::gtr::brent_bracketed::BrentBracketed;
use crate::gtr::expanding_bracket::{
  Minimum, MinimumAt, OuterCosts, RangeEnd, STEP_GROWTH, SearchRange, minimize_with_expanding_bracket,
};
use crate::gtr::get_gtr::UNIT_RATE;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::{InferGtrOptions, InferGtrResult, MutationCounts, infer_gtr_from_counts};
use crate::gtr::partition_model::PartitionModel;
use crate::partition::marginal::shared::update::{MarginalBackward, MarginalPasses, MarginalUpdate, TransitionCounts};
use crate::progress::LogSink;
use crate::{make_internal_report, make_report};
use crate::{progress_info, progress_warn};
use argmin::core::{CostFunction, Error, Executor};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use log::debug;
use ordered_float::OrderedFloat;
use std::cell::{Cell, RefCell};
use std::iter::successors;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_primitives::LogLh;

const SQRT_RATE_LOWER_FACTOR: f64 = 0.01;

const SQRT_RATE_UPPER_FACTOR: f64 = 100.0;

const SQRT_RATE_MAX_ITER: u64 = 500;

const RATE_RANGE_FACTOR: f64 = 1e20;

const RATE_STEP: f64 = 0.1;

const RATE_ABS_TOL: f64 = 1e-5;

const FLAT_COST_REL_TOL: f64 = 1e-12;

const CURVED_COST_ABS_TOL: f64 = 1e-3;

const CURVED_COST_REL_TOL: f64 = 1e-4;

const MAX_RATE_SEARCHES: usize = 3;

#[expect(
  clippy::too_many_arguments,
  reason = "the partition, model and data come from the caller, and the cancellation and log sinks are run services of the caller; no type holds both groups"
)]
pub(crate) fn refine_gtr<P: TransitionCounts>(
  partition: &P,
  gtr: GTR,
  input: &P::BackwardInput,
  refinement: &GtrRefinement,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<(GTR, MarginalUpdate<P::Node, P::Backward, P::Forward, P::Estimate>), Report>
where
  P::Node: Clone,
{
  let mut counted = partition.marginal_update(&gtr, graph, branch_lengths, input, cancel)?;
  progress_info!(
    log,
    "GTR refinement: initial log likelihood = {:.4}",
    counted.log_lh.value()
  );
  let mut gtr = gtr;
  let mut rated: Option<RatedMessages<P>> = None;
  for i in 0..=refinement.iterations {
    let backward = rated.as_ref().map_or(&counted.edges.backward, |rated| &rated.backward);
    let counts = partition.count_transitions(
      &gtr,
      graph,
      branch_lengths,
      &counted.node_states,
      backward,
      &counted.edges.forward,
    )?;
    gtr = infer_gtr(&counts, &refinement.inference, gtr.pi().len(), log)?;
    if rated.is_none() {
      counted = partition.marginal_update(
        &gtr,
        graph,
        branch_lengths,
        P::backward_input(&counted.node_states),
        cancel,
      )?;
      debug!(
        "GTR refinement: log likelihood under the first fitted model = {:.4}",
        counted.log_lh.value()
      );
    }
    let nodes = rated.as_ref().map_or(&counted.node_states, |rated| &rated.nodes);
    let (rated_gtr, nodes, backward) = rate_step(
      partition,
      gtr,
      nodes,
      graph,
      branch_lengths,
      RateRangeEdge::KeepStart,
      cancel,
      log,
    )?;
    gtr = rated_gtr;
    rated = Some(RatedMessages { nodes, backward });
    debug!("GTR refinement: iteration {i}, mu = {:.6}", gtr.mu());
  }

  if let Some(correction) = refinement.sampling_bias_correction {
    gtr.set_mu(gtr.mu() * correction)?;
    progress_info!(
      log,
      "Applied sampling bias correction {correction:.4}, mu = {:.6}",
      gtr.mu()
    );
  }

  let nodes = rated.as_ref().map_or(&counted.node_states, |rated| &rated.nodes);
  let update = partition.marginal_update(&gtr, graph, branch_lengths, P::backward_input(nodes), cancel)?;
  log_final(&gtr, update.log_lh, log);
  Ok((gtr, update))
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct GtrRefinement {
  pub(crate) iterations: usize,
  pub(crate) inference: InferGtrOptions,
  pub(crate) sampling_bias_correction: Option<f64>,
}

#[expect(
  clippy::too_many_arguments,
  reason = "the partition, model and data come from the caller, and the cancellation and log sinks are run services of the caller; no type holds both groups"
)]
pub(crate) fn rate_step<P: MarginalPasses>(
  partition: &P,
  gtr: GTR,
  nodes: &NodeMap<P::Node>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  range_edge: RateRangeEdge,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<RateStepResult<P>, Report> {
  let choice = estimate_gtr_rate(partition, &gtr, nodes, graph, branch_lengths, range_edge, cancel, log)?;
  let mut gtr = gtr;
  gtr.set_mu(choice.mu)?;
  let MarginalBackward { node_states, backward } =
    partition.marginal_backward(&gtr, graph, branch_lengths, &P::fresh_backward_input(nodes), cancel)?;
  Ok((gtr, node_states, backward))
}

#[expect(
  clippy::too_many_arguments,
  reason = "the partition, model and data come from the caller, and the cancellation and log sinks are run services of the caller; no type holds both groups"
)]
pub(crate) fn estimate_gtr_rate<P: MarginalPasses>(
  partition: &P,
  gtr: &GTR,
  nodes: &NodeMap<P::Node>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  range_edge: RateRangeEdge,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<RateChoice, Report> {
  search_rate(gtr.mu(), None, range_edge, log, |mu| {
    let mut candidate = gtr.clone();
    candidate.set_mu(mu)?;
    Ok(-gtr_log_lh(partition, &candidate, nodes, graph, branch_lengths, cancel)?.value())
  })
}

pub(crate) fn gtr_log_lh<P: MarginalPasses>(
  partition: &P,
  gtr: &GTR,
  nodes: &NodeMap<P::Node>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
) -> Result<LogLh, Report> {
  let MarginalBackward { node_states, .. } =
    partition.marginal_backward(gtr, graph, branch_lengths, &P::fresh_backward_input(nodes), cancel)?;
  partition.root_log_lh(graph, &node_states)
}

pub(crate) fn estimate_mixture_rate(
  model: &PartitionModel,
  log_lh: impl Fn(&PartitionModel) -> Result<LogLh, Report>,
  range_edge: RateRangeEdge,
  log: &dyn LogSink,
) -> Result<RateChoice, Report> {
  search_rate(model.gtr().mu(), None, range_edge, log, |mu| {
    let mut gtr = model.gtr().clone();
    gtr.set_mu(mu)?;
    Ok(-log_lh(&model.clone().with_gtr(gtr))?.value())
  })
}

type RateStepResult<P> = (
  GTR,
  NodeMap<<P as MarginalPasses>::Node>,
  EdgeMap<<P as MarginalPasses>::Backward>,
);

struct RatedMessages<P: MarginalPasses> {
  nodes: NodeMap<P::Node>,
  backward: EdgeMap<P::Backward>,
}

fn infer_gtr(
  counts: &MutationCounts,
  options: &InferGtrOptions,
  n_states: usize,
  log: &dyn LogSink,
) -> Result<GTR, Report> {
  let result = infer_gtr_from_counts(counts, options, log)?;
  build_gtr_from_inference(n_states, &result)
}

pub(crate) fn build_gtr_from_inference(n_states: usize, result: &InferGtrResult) -> Result<GTR, Report> {
  GTR::builder()
    .n_states(n_states)
    .mu(result.mu)
    .W(result.W.clone())
    .pi(result.pi.clone())
    .build()
}

fn log_final(gtr: &GTR, log_lh: LogLh, log: &dyn LogSink) {
  progress_info!(
    log,
    "GTR refinement: final log likelihood = {:.4}, mu = {:.6}, pi = {:?}",
    log_lh.value(),
    gtr.mu(),
    gtr.pi()
  );
}

pub(crate) fn search_rate(
  start: f64,
  start_cost: Option<f64>,
  range_edge: RateRangeEdge,
  log: &dyn LogSink,
  cost: impl Fn(f64) -> Result<f64, Report>,
) -> Result<RateChoice, Report> {
  let evaluations = Cell::new(0_usize);
  let first_error = RefCell::new(None::<Report>);
  let cost = |mu: f64| -> f64 {
    evaluations.set(evaluations.get() + 1);
    cost(mu).unwrap_or_else(|error| {
      progress_warn!(
        log,
        "GTR rate optimization: the likelihood failed at mu = {mu:.6e}: {error:#}"
      );
      first_error.borrow_mut().get_or_insert(error);
      f64::INFINITY
    })
  };
  let chosen = match range_edge {
    RateRangeEdge::KeepStart => match search_sqrt_rate(start, &cost)? {
      SqrtRateSearch::Optimum(optimum) => optimum,
      SqrtRateSearch::Unbracketed { start, .. } => start,
    },
    RateRangeEdge::LowerCostEnd => match search_sqrt_rate(start, &cost)? {
      SqrtRateSearch::Optimum(optimum) => optimum,
      SqrtRateSearch::Unbracketed { lower, upper, .. } => {
        if lower.cost <= upper.cost {
          lower
        } else {
          upper
        }
      },
    },
    RateRangeEdge::Expand { center } => search_ln_rate(start, start_cost, &ln_rate_range(center), &cost)?,
  };
  if !chosen.cost.is_finite() {
    let context =
      format!("GTR rate optimization from mu = {start:.6e}: the likelihood at the chosen rate is not finite");
    return Err(match first_error.into_inner() {
      Some(error) => error.wrap_err(context),
      None => make_report!("{context}: it is zero"),
    });
  }
  debug!(
    "GTR rate optimization: mu = {:.6e} ({:?}) from {start:.6e} after {} likelihood evaluations",
    chosen.mu,
    chosen.case,
    evaluations.get()
  );
  Ok(RateChoice {
    mu: chosen.mu,
    cost: chosen.cost,
    case: chosen.case,
    evaluations: evaluations.get(),
  })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct RateChoice {
  pub(crate) mu: f64,
  pub(crate) cost: f64,
  pub(crate) case: RateCase,
  pub(crate) evaluations: usize,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum RateRangeEdge {
  KeepStart,
  LowerCostEnd,
  Expand { center: f64 },
}

pub(crate) fn ln_rate_range(center: f64) -> SearchRange {
  let center = if center.is_finite() && center > 0.0 {
    center
  } else {
    UNIT_RATE
  };
  let half_width = RATE_RANGE_FACTOR.ln();
  SearchRange {
    lower: center.ln() - half_width,
    upper: center.ln() + half_width,
    step: RATE_STEP,
    abs_tol: RATE_ABS_TOL,
  }
}

fn search_sqrt_rate(start: f64, cost: &impl Fn(f64) -> f64) -> Result<SqrtRateSearch, Report> {
  let sqrt_start = start.sqrt();
  let lo = SQRT_RATE_LOWER_FACTOR * sqrt_start;
  let hi = SQRT_RATE_UPPER_FACTOR * sqrt_start;
  let sqrt_cost = |sqrt_mu: f64| cost(sqrt_mu * sqrt_mu);

  let cost_lo = sqrt_cost(lo);
  let cost_mid = sqrt_cost(sqrt_start);
  let cost_hi = sqrt_cost(hi);

  if cost_mid < cost_lo && cost_mid < cost_hi {
    let solver = BrentBracketed::builder()
      .xa(lo)
      .xb(sqrt_start)
      .xc(hi)
      .fxb(cost_mid)
      .build();
    let sqrt_rate_cost = SqrtRateCost { cost: &sqrt_cost };
    let res = Executor::new(&sqrt_rate_cost, solver)
      .configure(|cfg| cfg.max_iters(SQRT_RATE_MAX_ITER))
      .run()
      .map_err(|e| make_internal_report!("GTR rate optimization: argmin BrentBracketed failed: {e}"))?;
    let state = res.state();
    let sqrt_mu = state
      .best_param
      .ok_or_else(|| make_internal_report!("GTR rate optimization: solver succeeded but reported no best_param"))?;
    return Ok(SqrtRateSearch::Optimum(RateEvaluation {
      mu: sqrt_mu * sqrt_mu,
      cost: state.best_cost,
      case: RateCase::Optimum,
    }));
  }
  Ok(SqrtRateSearch::Unbracketed {
    start: RateEvaluation {
      mu: start,
      cost: cost_mid,
      case: RateCase::Start,
    },
    lower: RateEvaluation {
      mu: lo * lo,
      cost: cost_lo,
      case: RateCase::End(RangeEnd::Lower),
    },
    upper: RateEvaluation {
      mu: hi * hi,
      cost: cost_hi,
      case: RateCase::End(RangeEnd::Upper),
    },
  })
}

fn search_ln_rate(
  start: f64,
  start_cost: Option<f64>,
  range: &SearchRange,
  cost: &impl Fn(f64) -> f64,
) -> Result<RateEvaluation, Report> {
  let (from, start_cost) = if start.is_finite() && start > 0.0 {
    (start.ln(), start_cost)
  } else {
    (f64::midpoint(range.lower, range.upper), None)
  };
  let mut minimum = minimize_ln_rate(range, from, start_cost, start, cost)?;
  for _ in 1..MAX_RATE_SEARCHES {
    match continuation(range, minimum, cost) {
      Continuation::Accept(chosen) => return Ok(chosen),
      Continuation::SearchFrom(from) => minimum = minimize_ln_rate(range, from, None, start, cost)?,
    }
  }
  Ok(minimum.at)
}

fn minimize_ln_rate(
  range: &SearchRange,
  from: f64,
  from_cost: Option<f64>,
  start: f64,
  cost: &impl Fn(f64) -> f64,
) -> Result<LnRateMinimum, Report> {
  let Minimum {
    x,
    cost: min_cost,
    at,
    outer,
    ..
  } = minimize_with_expanding_bracket(range, from, from_cost, |ln_mu| Ok(cost(ln_mu.exp())))
    .wrap_err_with(|| format!("When searching the substitution rate from mu = {start:.6e}"))?;
  Ok(LnRateMinimum {
    at: RateEvaluation {
      mu: x.exp(),
      cost: min_cost,
      case: match at {
        MinimumAt::Interior => RateCase::Optimum,
        MinimumAt::End(end) => RateCase::End(end),
      },
    },
    curved: outer.is_some_and(|outer| is_curved(min_cost, outer)),
  })
}

fn is_curved(minimum: f64, outer: OuterCosts) -> bool {
  let rise = CURVED_COST_ABS_TOL.max(CURVED_COST_REL_TOL * minimum.abs());
  minimum.is_finite()
    && [outer.a, outer.c]
      .into_iter()
      .all(|outer| outer.is_finite() && outer - minimum > rise)
}

fn continuation(range: &SearchRange, minimum: LnRateMinimum, cost: &impl Fn(f64) -> f64) -> Continuation {
  let LnRateMinimum { at: minimum, curved } = minimum;
  if curved {
    return Continuation::Accept(minimum);
  }
  let ends = match minimum.case {
    RateCase::End(end) => vec![(end, minimum)],
    RateCase::Optimum | RateCase::Start => [RangeEnd::Lower, RangeEnd::Upper]
      .into_iter()
      .map(|end| {
        let mu = range.end(end).exp();
        let at_end = RateEvaluation {
          mu,
          cost: cost(mu),
          case: RateCase::End(end),
        };
        (end, at_end)
      })
      .collect(),
  };
  let lowest_end = |keep: &dyn Fn(f64) -> bool| {
    ends
      .iter()
      .copied()
      .filter(|(_, at_end)| keep(at_end.cost))
      .min_by_key(|(_, at_end)| OrderedFloat(at_end.cost))
  };
  let from = minimum.mu.ln();
  if let Some((end, _)) = lowest_end(&|end_cost| end_cost < minimum.cost && !is_flat(end_cost, minimum.cost)) {
    return Continuation::SearchFrom(
      leave_plateau(range, from, end, minimum.cost, cost).unwrap_or_else(|| range.end(end)),
    );
  }
  match lowest_end(&|end_cost| is_flat(end_cost, minimum.cost)) {
    Some((end, at_end)) => leave_plateau(range, from, end.opposite(), minimum.cost, cost)
      .map_or(Continuation::Accept(at_end), Continuation::SearchFrom),
    None => Continuation::Accept(minimum),
  }
}

#[derive(Clone, Copy, Debug)]
struct LnRateMinimum {
  at: RateEvaluation,
  curved: bool,
}

enum Continuation {
  Accept(RateEvaluation),
  SearchFrom(f64),
}

fn leave_plateau(
  range: &SearchRange,
  from: f64,
  toward: RangeEnd,
  plateau_cost: f64,
  cost: &impl Fn(f64) -> f64,
) -> Option<f64> {
  let bound = range.end(toward);
  let distance = (bound - from).abs();
  let direction = (bound - from).signum();
  successors(Some(range.step), |step| Some(step * STEP_GROWTH))
    .take_while_inclusive(|&step| step < distance)
    .map(|step| range.clamp(from + direction * step.min(distance)))
    .find_map(|ln_mu| {
      let at = cost(ln_mu.exp());
      if is_flat(at, plateau_cost) {
        None
      } else {
        Some((at < plateau_cost).then_some(ln_mu))
      }
    })
    .flatten()
}

fn is_flat(cost: f64, plateau_cost: f64) -> bool {
  (cost - plateau_cost).abs() <= FLAT_COST_REL_TOL * plateau_cost.abs()
}

enum SqrtRateSearch {
  Optimum(RateEvaluation),
  Unbracketed {
    start: RateEvaluation,
    lower: RateEvaluation,
    upper: RateEvaluation,
  },
}

#[derive(Clone, Copy, Debug)]
struct RateEvaluation {
  mu: f64,
  cost: f64,
  case: RateCase,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RateCase {
  Optimum,
  Start,
  End(RangeEnd),
}

impl<F> CostFunction for &SqrtRateCost<'_, F>
where
  F: Fn(f64) -> f64,
{
  type Param = f64;
  type Output = f64;

  fn cost(&self, sqrt_mu: &Self::Param) -> Result<Self::Output, Error> {
    Ok((self.cost)(*sqrt_mu))
  }
}

struct SqrtRateCost<'a, F> {
  cost: &'a F,
}
