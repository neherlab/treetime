use crate::gtr::expanding_bracket::RangeEnd;
use crate::gtr::gamma::GammaRates;
use crate::gtr::partition_model::PartitionModel;
use crate::gtr::refinement::{RateCase, RateChoice, RateRangeEdge, estimate_mixture_rate};
use crate::partition::marginal::reconstruction::{MarginalReconstruction, ReconstructionRef};
use crate::partition::set::gamma_shape_estimates;
use crate::progress::{LogSink, NoopProgress};
use crate::{progress_info, progress_warn};
use eyre::Report;
use itertools::{Itertools, izip};
use log::debug;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;

const ROUND_GAIN_TOL: f64 = 1e-3;

const MAX_ROUNDS: usize = 20;

pub(crate) fn estimate_rates_and_shapes(
  reconstructions: Vec<MarginalReconstruction>,
  estimated: &[bool],
  labels: &[String],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  log: &dyn LogSink,
) -> Result<RateEstimates, Report> {
  let mut rates = vec![None; reconstructions.len()];
  let reconstructions = izip!(reconstructions, estimated, &mut rates)
    .map(|(reconstruction, &estimated, rate)| {
      if !estimated || reconstruction.model().categories() > 1 {
        return Ok(reconstruction);
      }
      let (reconstruction, choice) =
        reconstruction.with_estimated_rate(graph, branch_lengths, RateRangeEdge::Expand, log)?;
      *rate = Some(choice);
      Ok(reconstruction)
    })
    .collect::<Result<Vec<_>, Report>>()?;
  let estimates = if reconstructions
    .iter()
    .any(|reconstruction| reconstruction.model().categories() > 1)
  {
    estimate_mixture_models(reconstructions, estimated, &mut rates, labels, graph, branch_lengths, log)?
  } else {
    RateEstimates {
      reconstructions,
      rounds: 0,
    }
  };
  for (label, rate) in izip!(labels, rates) {
    if let Some(rate) = rate {
      report_rate(label, rate, log);
    }
  }
  Ok(estimates)
}

pub(crate) struct RateEstimates {
  pub(crate) reconstructions: Vec<MarginalReconstruction>,
  pub(crate) rounds: usize,
}

pub(crate) fn alternate<S>(
  start: S,
  rate_step: impl Fn(&S) -> Result<S, Report>,
  shape_step: impl Fn(&S) -> Result<S, Report>,
  objective: impl Fn(&S) -> Result<f64, Report>,
  log: &dyn LogSink,
) -> Result<Alternation<S>, Report> {
  let mut state = start;
  let mut value = objective(&state)?;
  for round in 1..=MAX_ROUNDS {
    let next = shape_step(&rate_step(&state)?)?;
    let next_value = objective(&next)?;
    let gain = next_value - value;
    if gain < -ROUND_GAIN_TOL {
      progress_warn!(
        log,
        "Rates and gamma shapes: round {round} lowered the mixture log likelihood from {value:.6} to {next_value:.6}, \
         so the estimate keeps the rates and gamma shapes from before that round"
      );
      return Ok(Alternation { state, rounds: round });
    }
    if gain < ROUND_GAIN_TOL {
      let state = if gain < 0.0 { state } else { next };
      return Ok(Alternation { state, rounds: round });
    }
    (state, value) = (next, next_value);
  }
  progress_warn!(
    log,
    "Rates and gamma shapes: the mixture log likelihood still rose by more than {ROUND_GAIN_TOL} in round \
     {MAX_ROUNDS}, the last round, so the rates and gamma shapes may not be a joint optimum"
  );
  Ok(Alternation {
    state,
    rounds: MAX_ROUNDS,
  })
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Alternation<S> {
  pub(crate) state: S,
  pub(crate) rounds: usize,
}

fn estimate_mixture_models(
  reconstructions: Vec<MarginalReconstruction>,
  estimated: &[bool],
  rates: &mut [Option<RateChoice>],
  labels: &[String],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  log: &dyn LogSink,
) -> Result<RateEstimates, Report> {
  let mixture = reconstructions
    .iter()
    .map(|reconstruction| reconstruction.model().categories() > 1)
    .collect_vec();
  let (
    MixtureModels {
      models,
      rates: mixture_rates,
    },
    rounds,
  ) = {
    let views = reconstructions.iter().map(MarginalReconstruction::view).collect_vec();
    let rated = izip!(&mixture, estimated)
      .map(|(&mixture, &estimated)| mixture && estimated)
      .collect_vec();
    let start = MixtureModels {
      models: views.iter().map(|view| view.model().clone()).collect(),
      rates: vec![None; views.len()],
    };
    let Alternation { state, rounds } = alternate(
      start,
      |state| mixture_rate_step(&views, &rated, state, graph, branch_lengths, log),
      |state| mixture_shape_step(&views, state, graph, branch_lengths),
      |state| mixture_log_lh(&views, &mixture, &state.models, graph, branch_lengths),
      log,
    )?;
    debug!("Rates and gamma shapes: {rounds} rounds");
    (state, rounds)
  };
  for (label, model, rate, mixture_rate) in izip!(labels, &models, rates, mixture_rates) {
    if let Some(shape) = model.gamma().shape() {
      progress_info!(log, "{label}: gamma shape {shape:.4}");
    }
    if mixture_rate.is_some() {
      *rate = mixture_rate;
    }
  }
  let reconstructions = izip!(reconstructions, models, mixture)
    .map(|(reconstruction, model, mixture)| {
      if mixture {
        reconstruction.with_model(model)
      } else {
        reconstruction
      }
    })
    .collect();
  Ok(RateEstimates {
    reconstructions,
    rounds,
  })
}

fn mixture_rate_step(
  views: &[ReconstructionRef<'_>],
  rated: &[bool],
  state: &MixtureModels,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  log: &dyn LogSink,
) -> Result<MixtureModels, Report> {
  let mut next = state.clone();
  izip!(views, rated, &mut next.models, &mut next.rates)
    .filter(|(_, rated, _, _)| **rated)
    .try_for_each(|(view, _, model, rate)| {
      let choice = estimate_mixture_rate(
        model,
        |candidate| view.mixture_log_lh(candidate, graph, branch_lengths),
        RateRangeEdge::Expand,
        log,
      )?;
      *model = model.clone().with_mu(choice.mu)?;
      *rate = Some(choice);
      Ok::<(), Report>(())
    })?;
  Ok(next)
}

fn mixture_shape_step(
  views: &[ReconstructionRef<'_>],
  state: &MixtureModels,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
) -> Result<MixtureModels, Report> {
  let shapes = gamma_shape_estimates(views, &state.models, graph, branch_lengths, &NoopProgress)?;
  let models = izip!(&state.models, shapes)
    .map(|(model, shape)| match shape {
      Some(shape) => Ok(model.clone().with_gamma(GammaRates::new(model.categories(), shape)?)),
      None => Ok(model.clone()),
    })
    .collect::<Result<Vec<_>, Report>>()?;
  Ok(MixtureModels {
    models,
    rates: state.rates.clone(),
  })
}

fn mixture_log_lh(
  views: &[ReconstructionRef<'_>],
  mixture: &[bool],
  models: &[PartitionModel],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
) -> Result<f64, Report> {
  izip!(views, mixture, models)
    .filter(|(_, mixture, _)| **mixture)
    .map(|(view, _, model)| Ok(view.mixture_log_lh(model, graph, branch_lengths)?.value()))
    .sum()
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

#[derive(Clone, Debug)]
struct MixtureModels {
  models: Vec<PartitionModel>,
  rates: Vec<Option<RateChoice>>,
}
