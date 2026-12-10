use crate::cancel::Cancel;
use crate::gtr::expanding_bracket::{RangeEnd, SearchRange};
use crate::gtr::gamma::{GammaRates, INITIAL_GAMMA_SHAPE};
use crate::gtr::gamma_shape::{ShapeEstimate, optimize_gamma_shape, shape_at, shape_range};
use crate::gtr::partition_model::PartitionModel;
use crate::gtr::refinement::{RateCase, RateChoice, RateRangeEdge, ln_rate_range, search_rate};
use crate::partition::marginal::reconstruction::{MarginalReconstruction, ReconstructionRef};
use crate::partition::set::gamma_shape_groups;
use crate::progress::LogSink;
use crate::{progress_info, progress_warn};
use eyre::Report;
use itertools::{Itertools, izip};
use log::debug;
use std::cell::Cell;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_primitives::LogLh;
use treetime_utils::fmt::string::counted;

const ROUND_GAIN_TOL: f64 = 1e-3;

const MAX_ROUNDS: usize = 20;

const NEWTON_STEP: f64 = 1e-2;

const NEWTON_TRIALS: [f64; 4] = [1.0, 0.5, 0.25, 0.125];

pub(crate) fn estimate_rates_and_shapes(
  reconstructions: Vec<MarginalReconstruction>,
  estimated: &[bool],
  labels: &[String],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<Vec<MarginalReconstruction>, Report> {
  let mut rates = vec![None; reconstructions.len()];
  let reconstructions = izip!(reconstructions, estimated, &mut rates)
    .map(|(reconstruction, &estimated, rate)| {
      if !estimated || reconstruction.model().categories() > 1 {
        return Ok(reconstruction);
      }
      let center = reconstruction.model().gtr().mu();
      let (reconstruction, choice) =
        reconstruction.with_estimated_rate(graph, branch_lengths, RateRangeEdge::Expand { center }, cancel, log)?;
      *rate = Some(choice);
      Ok(reconstruction)
    })
    .collect::<Result<Vec<_>, Report>>()?;
  let mut models = reconstructions
    .iter()
    .map(|reconstruction| reconstruction.model().clone())
    .collect_vec();
  {
    let views = reconstructions.iter().map(MarginalReconstruction::view).collect_vec();
    for group in gamma_shape_groups(&models) {
      let estimate = estimate_group(
        &Group {
          members: &group,
          views: &views,
          models: &models,
          estimated,
          labels,
        },
        graph,
        branch_lengths,
        cancel,
        log,
      )?;
      for (&index, &rate, choice) in izip!(&group, &estimate.rates, estimate.choices) {
        let categories = models[index].categories();
        let model = models[index].clone();
        let model = if estimated[index] { model.with_mu(rate)? } else { model };
        models[index] = model.with_gamma(GammaRates::new(categories, estimate.shape)?);
        progress_info!(log, "{}: gamma shape {:.4}", labels[index], estimate.shape);
        if choice.is_some() {
          rates[index] = choice;
        }
      }
    }
  }
  for (label, rate) in izip!(labels, rates) {
    if let Some(rate) = rate {
      report_rate(label, rate, log);
    }
  }
  Ok(
    izip!(reconstructions, models)
      .map(|(reconstruction, model)| {
        if model.categories() > 1 {
          reconstruction.with_model(model)
        } else {
          reconstruction
        }
      })
      .collect(),
  )
}

fn estimate_group(
  group: &Group<'_>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<GroupEstimate, Report> {
  let Group {
    members,
    views,
    models,
    estimated,
    labels,
  } = *group;
  let label = members.iter().map(|&index| &labels[index]).join(", ");
  let start_shape = models[members[0]].gamma().shape().unwrap_or(INITIAL_GAMMA_SHAPE);
  let start_rates = members.iter().map(|&index| models[index].gtr().mu()).collect_vec();
  let moving = members.iter().map(|&index| estimated[index]).collect_vec();
  let evaluations = Cell::new(0_usize);
  let member_cost = |member: usize, mu: f64, shape: f64| -> Result<f64, Report> {
    let index = members[member];
    let model = &models[index];
    let model = model
      .clone()
      .with_mu(mu)?
      .with_gamma(GammaRates::new(model.categories(), shape)?);
    evaluations.set(evaluations.get() + 1);
    Ok(
      -views[index]
        .mixture_log_lh(&model, graph, branch_lengths, cancel)?
        .value(),
    )
  };
  if !moving.contains(&true) {
    let ShapeEstimate { shape, .. } = optimize_gamma_shape(start_shape, None, |shape| {
      izip!(0.., &start_rates)
        .map(|(member, &mu)| Ok(LogLh::new(-member_cost(member, mu, shape)?)))
        .collect()
    })?;
    return Ok(GroupEstimate {
      rates: start_rates,
      shape,
      choices: vec![None; members.len()],
    });
  }
  let start = GroupState {
    costs: izip!(0.., &start_rates)
      .map(|(member, &mu)| member_cost(member, mu, start_shape))
      .try_collect()?,
    rates: start_rates.clone(),
    shape: start_shape,
    cases: vec![None; members.len()],
  };
  let problem = GroupRounds {
    label: &label,
    moving,
    centers: start_rates,
    member_cost: &member_cost,
    evaluations: &evaluations,
    log,
  };
  let Joint { state, rounds } = estimate_jointly(&problem, start, &label, log)?;
  let evaluations = evaluations.get();
  progress_info!(
    log,
    "{label}: substitution rates and gamma shape estimated together in {} and {evaluations} likelihood evaluations",
    counted(rounds, "round")
  );
  Ok(GroupEstimate {
    choices: izip!(&state.rates, &state.costs, &state.cases)
      .map(|(&mu, &cost, case)| {
        case.map(|case| RateChoice {
          mu,
          cost,
          case,
          evaluations,
        })
      })
      .collect(),
    rates: state.rates,
    shape: state.shape,
  })
}

pub(crate) fn estimate_jointly<R: JointRounds>(
  rounds: &R,
  start: R::State,
  label: &str,
  log: &dyn LogSink,
) -> Result<Joint<R::State>, Report> {
  let mut state = start;
  let mut log_lh = rounds.log_lh(&state);
  let mut closing = false;
  for round in 1..=MAX_ROUNDS {
    let evaluations = rounds.evaluations();
    let forced = match round {
      1 => Some(CoordinateReason::FirstRound),
      MAX_ROUNDS => Some(CoordinateReason::LastRound),
      _ => closing.then_some(CoordinateReason::AfterSmallNewtonGain),
    };
    let (next, kind) = match forced {
      Some(reason) => (rounds.coordinate(&state)?, RoundKind::Coordinate(reason)),
      None => match rounds.newton(&state)? {
        Newton::Step(next) => (next, RoundKind::Newton),
        Newton::NoStep(reason) => (
          rounds.coordinate(&state)?,
          RoundKind::Coordinate(CoordinateReason::NoNewtonStep(reason)),
        ),
      },
    };
    let next_log_lh = rounds.log_lh(&next);
    let gain = next_log_lh - log_lh;
    debug!(
      "{label}: round {round}, {kind:?}, mixture log likelihood {next_log_lh:.6}, gain {gain:.6}, {} likelihood \
       evaluations",
      rounds.evaluations() - evaluations
    );
    if gain < -ROUND_GAIN_TOL {
      progress_warn!(
        log,
        "{label}: round {round} lowered the mixture log likelihood from {log_lh:.6} to {next_log_lh:.6}, so the \
         estimate keeps the rates and gamma shape from before that round"
      );
      return Ok(Joint { state, rounds: round });
    }
    if matches!(kind, RoundKind::Coordinate(_)) && gain < ROUND_GAIN_TOL {
      let state = if gain < 0.0 { state } else { next };
      return Ok(Joint { state, rounds: round });
    }
    closing = matches!(kind, RoundKind::Newton) && gain < ROUND_GAIN_TOL;
    (state, log_lh) = (next, next_log_lh);
  }
  progress_warn!(
    log,
    "{label}: the mixture log likelihood still rose by more than {ROUND_GAIN_TOL} in round {MAX_ROUNDS}, the last \
     round, so the rates and gamma shape may not be a joint optimum"
  );
  Ok(Joint {
    state,
    rounds: MAX_ROUNDS,
  })
}

pub(crate) trait JointRounds {
  type State;

  fn log_lh(&self, state: &Self::State) -> f64;

  fn coordinate(&self, state: &Self::State) -> Result<Self::State, Report>;

  fn newton(&self, state: &Self::State) -> Result<Newton<Self::State>, Report>;

  fn evaluations(&self) -> usize;
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Joint<S> {
  pub(crate) state: S,
  pub(crate) rounds: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RoundKind {
  Coordinate(CoordinateReason),
  Newton,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CoordinateReason {
  FirstRound,
  LastRound,
  AfterSmallNewtonGain,
  NoNewtonStep(NoNewtonStep),
}

#[derive(Clone, Copy)]
struct Group<'a> {
  members: &'a [usize],
  views: &'a [ReconstructionRef<'a>],
  models: &'a [PartitionModel],
  estimated: &'a [bool],
  labels: &'a [String],
}

#[derive(Clone, Debug)]
struct GroupEstimate {
  rates: Vec<f64>,
  shape: f64,
  choices: Vec<Option<RateChoice>>,
}

struct GroupRounds<'a, F> {
  label: &'a str,
  moving: Vec<bool>,
  centers: Vec<f64>,
  member_cost: &'a F,
  evaluations: &'a Cell<usize>,
  log: &'a dyn LogSink,
}

impl<F> JointRounds for GroupRounds<'_, F>
where
  F: Fn(usize, f64, f64) -> Result<f64, Report>,
{
  type State = GroupState;

  fn log_lh(&self, state: &GroupState) -> f64 {
    -state.costs.iter().sum::<f64>()
  }

  fn coordinate(&self, state: &GroupState) -> Result<GroupState, Report> {
    let choices: Vec<Option<RateChoice>> = izip!(0.., &self.moving, &self.centers, &state.rates, &state.costs)
      .map(|(member, &moving, &center, &mu, &cost)| {
        moving
          .then(|| {
            search_rate(mu, Some(cost), RateRangeEdge::Expand { center }, self.log, |mu| {
              (self.member_cost)(member, mu, state.shape)
            })
          })
          .transpose()
      })
      .try_collect()?;
    let rates = izip!(&state.rates, &choices)
      .map(|(&mu, choice)| choice.map_or(mu, |choice| choice.mu))
      .collect_vec();
    let start_log_lhs = izip!(&state.costs, &choices)
      .map(|(&cost, choice)| LogLh::new(-choice.map_or(cost, |choice| choice.cost)))
      .collect_vec();
    let ShapeEstimate { shape, log_lhs, .. } = optimize_gamma_shape(state.shape, Some(&start_log_lhs), |shape| {
      izip!(0.., &rates)
        .map(|(member, &mu)| Ok(LogLh::new(-(self.member_cost)(member, mu, shape)?)))
        .collect()
    })?;
    Ok(GroupState {
      rates,
      shape,
      costs: log_lhs.iter().map(|log_lh| -log_lh.value()).collect(),
      cases: izip!(&state.cases, &choices)
        .map(|(&case, choice)| choice.map_or(case, |choice| Some(choice.case)))
        .collect(),
    })
  }

  fn newton(&self, state: &GroupState) -> Result<Newton<GroupState>, Report> {
    let interior = izip!(&self.moving, &state.cases).all(|(&moving, case)| !moving || *case == Some(RateCase::Optimum));
    if !interior {
      return Ok(Newton::NoStep(NoNewtonStep::RateAtRangeEnd));
    }
    let rate_at = |member: usize, u: &[f64]| {
      if self.moving[member] {
        u[member].exp()
      } else {
        state.rates[member]
      }
    };
    let at = JointPoint {
      u: state.rates.iter().map(|mu| mu.ln()).collect(),
      v: state.shape.ln(),
      costs: state.costs.clone(),
    };
    let bounds = JointBounds {
      u: self.centers.iter().map(|&center| ln_rate_range(center)).collect(),
      v: shape_range(),
    };
    let round = newton_round(
      &at,
      &self.moving,
      &bounds,
      |u, v| {
        let shape = shape_at(v);
        (0..u.len())
          .map(|member| (self.member_cost)(member, rate_at(member, u), shape))
          .collect()
      },
      self.label,
      self.log,
    );
    Ok(match round {
      Newton::Step(JointStep { to, predicted_gain }) => {
        debug!(
          "{}: Newton step with a predicted gain of {predicted_gain:.6}",
          self.label
        );
        Newton::Step(GroupState {
          rates: (0..to.u.len()).map(|member| rate_at(member, &to.u)).collect(),
          shape: shape_at(to.v),
          costs: to.costs,
          cases: state.cases.clone(),
        })
      },
      Newton::NoStep(reason) => Newton::NoStep(reason),
    })
  }

  fn evaluations(&self) -> usize {
    self.evaluations.get()
  }
}

pub(crate) fn newton_round(
  at: &JointPoint,
  moving: &[bool],
  bounds: &JointBounds,
  costs: impl Fn(&[f64], f64) -> Result<Vec<f64>, Report>,
  label: &str,
  log: &dyn LogSink,
) -> Newton<JointStep> {
  let h = NEWTON_STEP;
  let rates_inside = izip!(moving, &at.u, &bounds.u)
    .all(|(&moving, &u, range)| !moving || (range.lower <= u - h && u + h <= range.upper));
  if !rates_inside || at.v - h < bounds.v.lower || bounds.v.upper < at.v + h {
    return Newton::NoStep(NoNewtonStep::OutsideBounds);
  }
  let sample = |u: &[f64], v: f64| -> Vec<f64> {
    costs(u, v).unwrap_or_else(|error| {
      progress_warn!(
        log,
        "{label}: the likelihood failed in a Newton round at ln mu = {u:?}, ln gamma shape = {v:.6}: {error:#}"
      );
      vec![f64::INFINITY; at.costs.len()]
    })
  };
  let shifted = |du: f64| shift(&at.u, moving, |_| du);
  let samples = Samples {
    center: at.costs.clone(),
    u_plus: sample(&shifted(h), at.v),
    u_minus: sample(&shifted(-h), at.v),
    v_plus: sample(&at.u, at.v + h),
    v_minus: sample(&at.u, at.v - h),
    both_plus: sample(&shifted(h), at.v + h),
  };
  let step = match newton_step(&samples, moving, h) {
    Ok(step) => step,
    Err(reason) => return Newton::NoStep(reason),
  };
  let current: f64 = at.costs.iter().sum();
  NEWTON_TRIALS
    .iter()
    .map(|&t| JointPoint {
      u: shift(&at.u, moving, |member| t * step.p_u[member]),
      v: at.v + t * step.p_v,
      costs: vec![],
    })
    .filter(|trial| {
      izip!(moving, &trial.u, &bounds.u)
        .all(|(&moving, &u, range)| !moving || (range.lower + h <= u && u <= range.upper - h))
        && (bounds.v.lower..=bounds.v.upper).contains(&trial.v)
    })
    .find_map(|trial| {
      let costs = sample(&trial.u, trial.v);
      (costs.iter().sum::<f64>() < current).then_some(JointPoint { costs, ..trial })
    })
    .map_or(Newton::NoStep(NoNewtonStep::NoDecrease), |to| {
      Newton::Step(JointStep {
        to,
        predicted_gain: step.gain,
      })
    })
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Newton<S> {
  Step(S),
  NoStep(NoNewtonStep),
}

#[derive(Clone, Debug)]
pub(crate) struct JointBounds {
  pub(crate) u: Vec<SearchRange>,
  pub(crate) v: SearchRange,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct JointStep {
  pub(crate) to: JointPoint,
  pub(crate) predicted_gain: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct JointPoint {
  pub(crate) u: Vec<f64>,
  pub(crate) v: f64,
  pub(crate) costs: Vec<f64>,
}

#[derive(Clone, Debug)]
struct GroupState {
  rates: Vec<f64>,
  shape: f64,
  costs: Vec<f64>,
  cases: Vec<Option<RateCase>>,
}

fn shift(u: &[f64], moving: &[bool], by: impl Fn(usize) -> f64) -> Vec<f64> {
  izip!(0.., u, moving)
    .map(|(member, &u, &moving)| if moving { u + by(member) } else { u })
    .collect()
}

fn newton_step(samples: &Samples, moving: &[bool], h: f64) -> Result<NewtonStep, NoNewtonStep> {
  let Samples {
    center,
    u_plus,
    u_minus,
    v_plus,
    v_minus,
    both_plus,
  } = samples;
  if [center, u_plus, u_minus, v_plus, v_minus, both_plus]
    .iter()
    .any(|costs| costs.iter().any(|cost| !cost.is_finite()))
  {
    return Err(NoNewtonStep::NotFinite);
  }
  let g_v = izip!(v_plus, v_minus).map(|(plus, minus)| plus - minus).sum::<f64>() / (2.0 * h);
  let h_vv = izip!(v_plus, center, v_minus)
    .map(|(plus, center, minus)| plus - 2.0 * center + minus)
    .sum::<f64>()
    / (h * h);
  let rates = izip!(moving, center, u_plus, u_minus, v_plus, both_plus)
    .map(|(&moving, center, plus, minus, v_plus, both_plus)| {
      moving.then(|| RateTerms {
        g: (plus - minus) / (2.0 * h),
        h_uu: (plus - 2.0 * center + minus) / (h * h),
        h_uv: (both_plus - plus - v_plus + center) / (h * h),
      })
    })
    .collect_vec();
  let moving_terms = rates.iter().flatten();
  if moving_terms.clone().any(|terms| terms.h_uu <= 0.0) {
    return Err(NoNewtonStep::NotPositiveDefinite);
  }
  let schur = h_vv
    - moving_terms
      .clone()
      .map(|terms| terms.h_uv * terms.h_uv / terms.h_uu)
      .sum::<f64>();
  if schur <= 0.0 {
    return Err(NoNewtonStep::NotPositiveDefinite);
  }
  let p_v = -(g_v - moving_terms.map(|terms| terms.h_uv * terms.g / terms.h_uu).sum::<f64>()) / schur;
  let p_u = rates
    .iter()
    .map(|terms| terms.map_or(0.0, |terms| -(terms.g + terms.h_uv * p_v) / terms.h_uu))
    .collect_vec();
  let gain = -(izip!(&rates, &p_u)
    .map(|(terms, p)| terms.map_or(0.0, |terms| terms.g * p))
    .sum::<f64>()
    + g_v * p_v)
    / 2.0;
  if !p_v.is_finite() || !gain.is_finite() || p_u.iter().any(|p| !p.is_finite()) {
    return Err(NoNewtonStep::NotFinite);
  }
  if gain < ROUND_GAIN_TOL {
    return Err(NoNewtonStep::SmallGain);
  }
  Ok(NewtonStep { p_u, p_v, gain })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum NoNewtonStep {
  RateAtRangeEnd,
  OutsideBounds,
  NotFinite,
  NotPositiveDefinite,
  SmallGain,
  NoDecrease,
}

#[derive(Clone, Debug)]
struct Samples {
  center: Vec<f64>,
  u_plus: Vec<f64>,
  u_minus: Vec<f64>,
  v_plus: Vec<f64>,
  v_minus: Vec<f64>,
  both_plus: Vec<f64>,
}

#[derive(Clone, Copy, Debug)]
struct RateTerms {
  g: f64,
  h_uu: f64,
  h_uv: f64,
}

#[derive(Clone, Debug)]
struct NewtonStep {
  p_u: Vec<f64>,
  p_v: f64,
  gain: f64,
}

fn report_rate(label: &str, rate: RateChoice, log: &dyn LogSink) {
  match rate.case {
    RateCase::End(RangeEnd::Lower) => progress_warn!(
      log,
      "{label}: the likelihood still rises as the substitution rate falls to mu = {:.3e}, the lower end of the \
       search, so the data do not bound the rate. An alignment without changes on the tree gives this. The \
       reconstruction uses this rate",
      rate.mu
    ),
    RateCase::End(RangeEnd::Upper) => progress_warn!(
      log,
      "{label}: the likelihood still rises as the substitution rate grows to mu = {:.3e}, the upper end of the \
       search, so the data do not bound the rate. A saturated alignment, whose sequences differ at most sites, \
       gives this. The reconstruction uses this rate",
      rate.mu
    ),
    RateCase::Optimum | RateCase::Start => {},
  }
  progress_info!(
    log,
    "{label}: substitution rate mu = {:.6e} per unit of the input branch length, estimated by maximum likelihood \
     in {} likelihood evaluations",
    rate.mu,
    rate.evaluations
  );
}
