use crate::branch_lengths::one_mutation;
use crate::clock::clock_model::ClockModel;
use crate::clock::date_constraints::DateConstraints;
use crate::coalescent::mean_field::CoalescentPrior;
use crate::optimize::gather::EdgeContributions;
use crate::optimize::indel::IndelPolicy;
use crate::partition::set::PartitionSet;
use crate::progress::LogSink;
use crate::timetree::branch_model::BranchModel;
use crate::timetree::inference::backward_pass::{
  BackwardInputs, ChildMessagesDisagree, ParentMessages, propagate_distributions_backward_on_graph,
};
use crate::timetree::inference::bad_branches::derive_bad_branches;
use crate::timetree::inference::branch_length_likelihood::compute_branch_length_distribution;
use crate::timetree::inference::forward_pass::{ForwardPassInputs, propagate_distributions_forward_on_graph};
use crate::timetree::inference::grid_request::{ClockRateEffect, GridOperation, GridRequest, WrapGridRequest};
use crate::timetree::inference::input_branch_length::InputBranchModel;
use crate::timetree::inference::result::{
  BranchLikelihood, NodePosterior, NodeTimes, PosteriorSummaries, PosteriorView, TimeInference,
  log_marginal_likelihood, runs_backwards,
};
use crate::{progress_info, progress_warn};
use eyre::Report;
use log::debug;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_graph::schedule::GraphSchedule;
use treetime_grid::{GridPointLimitExceeded, MaxGridPoints};
use treetime_ops::FftPlans;
use treetime_primitives::LogLh;
use treetime_utils::fmt::float::float_to_significant_digits;

pub(crate) const GRID_POINTS: usize = 300;

const _: () = assert!(
  GRID_POINTS < MaxGridPoints::MIN,
  "every grid point limit must admit the grids of GRID_POINTS points that every run creates"
);

pub(crate) const EPS: f64 = 5e-4;

pub(crate) const TRIM_EPS: f64 = 1e-9;

const MAX_SWEEPS: usize = 20;

const SWEEP_TOLERANCE: f64 = 1e-4;

pub(crate) fn run_timetree(
  inputs: &TimeInferenceInputs<'_>,
  coalescent: Option<&CoalescentPrior>,
  log: &dyn LogSink,
) -> Result<TimeInference, Report> {
  run_timetree_with(inputs, coalescent, ParentMessages::default(), log)
}

pub(crate) fn run_timetree_with(
  inputs: &TimeInferenceInputs<'_>,
  coalescent: Option<&CoalescentPrior>,
  parent_messages: ParentMessages,
  log: &dyn LogSink,
) -> Result<TimeInference, Report> {
  infer_times(inputs, coalescent, parent_messages, log).map_err(|report| {
    explain_inference_error(
      report,
      inputs.names,
      GridStage::TimeInference {
        clock_rate: inputs.clock_model.clock_rate(),
        clock_rate_fixed: inputs.clock_rate_fixed,
      },
    )
  })
}

fn infer_times(
  inputs: &TimeInferenceInputs<'_>,
  coalescent: Option<&CoalescentPrior>,
  parent_messages: ParentMessages,
  log: &dyn LogSink,
) -> Result<TimeInference, Report> {
  let TimeInferenceInputs {
    graph,
    date_constraints,
    leaf_bad_branches,
    gammas,
    branch_model,
    branch_lengths,
    names,
    clock_model,
    indel_policy,
    max_grid_points,
    fft_plans,
    posterior_summaries,
    ..
  } = *inputs;
  progress_info!(log, "# Running timetree inference");

  progress_info!(log, "## Using clock model");
  let clock_rate = clock_model.clock_rate();
  progress_info!(log, "**Clock rate:** {clock_rate:.6e}");

  let bad_branches = derive_bad_branches(graph, date_constraints, leaf_bad_branches)?;

  let branches = match branch_model {
    BranchModel::Input(model) => {
      progress_info!(log, "## Creating branch distributions from input lengths");
      create_branch_distributions_input_mode(graph, *model, branch_lengths, gammas, clock_rate, max_grid_points)?
    },
    BranchModel::Marginal(partitions) => {
      progress_info!(log, "## Computing branch distributions from partitions");
      compute_branch_distributions_marginal_mode(
        graph,
        partitions,
        branch_lengths,
        gammas,
        clock_rate,
        indel_policy,
        max_grid_points,
        log,
      )?
    },
  };

  let backward_inputs = BackwardInputs {
    constraints: date_constraints,
    coalescent_model: coalescent,
    bad_branches: &bad_branches,
    branches: &branches,
    max_points: max_grid_points,
    fft_plans,
  };
  let forward_inputs = ForwardPassInputs {
    constraints: date_constraints,
    bad_branches: &bad_branches,
    coalescent,
    names,
    branches: &branches,
    max_points: max_grid_points,
    fft_plans,
  };
  let (log_lh_time, posterior) = sweep_time_passes(
    graph,
    &backward_inputs,
    &forward_inputs,
    parent_messages,
    |key, view| NodePosterior::summarize(key, view, posterior_summaries),
    |posterior: &NodePosterior| posterior.likely_time,
    log,
  )?;
  if let Some(log_lh) = log_lh_time {
    progress_info!(log, "**Log marginal likelihood of node times:** {:.4}", log_lh.value());
  }

  progress_info!(log, "# Timetree inference completed");
  Ok(TimeInference {
    log_lh_time,
    bad_branches,
    branches,
    posterior,
    posterior_summaries,
  })
}

pub(crate) struct TimeInferenceInputs<'a> {
  pub graph: &'a Graph,
  pub date_constraints: &'a DateConstraints,
  pub leaf_bad_branches: &'a NodeMap<bool>,
  pub gammas: &'a EdgeMap<f64>,
  pub branch_model: &'a BranchModel,
  pub branch_lengths: &'a EdgeMap<Option<f64>>,
  pub names: &'a NodeNames,
  pub clock_model: &'a ClockModel,
  pub clock_rate_fixed: bool,
  pub indel_policy: IndelPolicy,
  pub max_grid_points: MaxGridPoints,
  pub fft_plans: &'a FftPlans,
  pub posterior_summaries: PosteriorSummaries,
}

pub(crate) fn explain_inference_error(report: Report, names: &NodeNames, stage: GridStage) -> Report {
  let disagreement = report
    .chain()
    .find_map(|cause| cause.downcast_ref::<ChildMessagesDisagree>())
    .copied();
  match disagreement {
    Some(ChildMessagesDisagree { node }) => {
      report.wrap_err(format!("The dates below node '{}' contradict each other", &names[node]))
    },
    None => explain_grid_point_limit(report, names, stage),
  }
}

pub(crate) fn explain_grid_point_limit(report: Report, names: &NodeNames, stage: GridStage) -> Report {
  let Some(exceeded) = report
    .chain()
    .find_map(|cause| cause.downcast_ref::<GridPointLimitExceeded>())
    .copied()
  else {
    return report;
  };
  let limit = exceeded.limit;
  let needs = match exceeded.required_points() {
    Some(points) => format!("a grid of {points} points, more than"),
    None => "a grid with more points than".to_owned(),
  };
  let label = |key: GraphNodeKey| format!("node '{}'", &names[key]);
  let explanation = report
    .downcast_ref::<GridRequest>()
    .map(|request| request.explain(&exceeded, &label));
  let (operation, attribution) = explanation.as_ref().map_or_else(
    || (String::new(), String::new()),
    |explanation| {
      (
        format!(" when {}", explanation.operation),
        format!(" {}", explanation.attribution),
      )
    },
  );
  let advice = explanation
    .as_ref()
    .and_then(|explanation| explanation.clock_rate_effect)
    .map_or_else(
      || "Raise --max-grid-points when enough memory is available.".to_owned(),
      |effect| clock_rate_advice(effect, stage),
    );
  let subject = stage.subject();
  report.wrap_err(format!(
    "{subject} needs {needs} the limit of {limit} (--max-grid-points){operation}.{attribution} {advice}"
  ))
}

fn clock_rate_advice(effect: ClockRateEffect, stage: GridStage) -> String {
  let (relation, width) = match effect {
    ClockRateEffect::Narrow => ("far above", "very narrow"),
    ClockRateEffect::Wide => ("far below", "very wide"),
    ClockRateEffect::Width => ("far from", "very narrow or very wide"),
  };
  let raise = "raise --max-grid-points when enough memory is available.";
  match stage {
    GridStage::TimeInference {
      clock_rate,
      clock_rate_fixed: true,
    } => format!(
      "The fixed --clock-rate {} may be {relation} the rate the data supports, which makes branch-time \
       distributions {width}. Check --clock-rate, or {raise}",
      float_to_significant_digits(clock_rate, 3)
    ),
    GridStage::TimeInference {
      clock_rate,
      clock_rate_fixed: false,
    } => format!(
      "The estimated clock rate {} may be {relation} the true rate, which makes branch-time distributions \
       {width}; errors in the input dates and weak temporal signal cause such estimates. Check the input dates, \
       set --clock-rate, or {raise}",
      float_to_significant_digits(clock_rate, 3)
    ),
    GridStage::ClockRateProbe { clock_rate } => format!(
      "The probe of the marginal likelihood tried the clock rate {}, which may be {relation} the true rate and \
       makes branch-time distributions {width}; errors in the input dates and weak temporal signal move the clock \
       rate estimate toward such rates. Check the input dates, set --clock-rate, or {raise}",
      float_to_significant_digits(clock_rate, 3)
    ),
  }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum GridStage {
  TimeInference { clock_rate: f64, clock_rate_fixed: bool },
  ClockRateProbe { clock_rate: f64 },
}

impl GridStage {
  fn subject(self) -> &'static str {
    match self {
      Self::TimeInference { .. } => "Time inference",
      Self::ClockRateProbe { .. } => "Estimating the clock rate from the marginal likelihood of the node times",
    }
  }
}

pub(crate) fn sweep_time_passes<S: Send + Sync>(
  graph: &Graph,
  backward_inputs: &BackwardInputs<'_>,
  forward_inputs: &ForwardPassInputs<'_>,
  parent_messages: ParentMessages,
  summarize: impl Fn(GraphNodeKey, PosteriorView<'_>) -> Result<S, Report> + Sync,
  likely_time: impl Fn(&S) -> Option<f64>,
  log: &dyn LogSink,
) -> Result<(Option<LogLh>, NodeMap<S>), Report> {
  let schedule = GraphSchedule::new(graph)?;
  let roots = schedule.roots().to_vec();
  let iterate = parent_messages == ParentMessages::AllEdges
    && schedule.preorder().iter().any(|&key| schedule.parents(key).len() > 1);
  let mut from_parents = EdgeMap::new();
  let mut previous: Option<NodeMap<Option<f64>>> = None;
  let mut sweep = 0;
  loop {
    sweep += 1;
    progress_info!(log, "## Propagating distributions backward");
    let backward = propagate_distributions_backward_on_graph(graph, backward_inputs, &from_parents, parent_messages)?;
    let log_lh_time = log_marginal_likelihood(&backward, &roots, backward_inputs.coalescent_model)?.map(LogLh::new);
    progress_info!(log, "## Propagating distributions forward");
    let (posterior, messages) =
      propagate_distributions_forward_on_graph(graph, forward_inputs, backward, &summarize, log)?;
    if !iterate {
      return Ok((log_lh_time, posterior));
    }
    let times: NodeMap<Option<f64>> = posterior.iter().map(|(key, node)| (key, likely_time(node))).collect();
    let change = previous.as_ref().map(|previous| largest_time_change(previous, &times));
    debug!("Timetree sweep {sweep}: largest change of a node time {change:?}");
    let settled = change.is_some_and(|change| change <= SWEEP_TOLERANCE);
    if settled || sweep == MAX_SWEEPS {
      if !settled {
        progress_warn!(
          log,
          "Timetree: the node times of a graph with reassortment did not settle within {MAX_SWEEPS} sweeps of message passing; the last relative change was {}",
          change.map_or_else(|| "unknown".to_owned(), |change| float_to_significant_digits(change, 3))
        );
      }
      progress_info!(
        log,
        "Timetree: message passing on a graph with reassortment took {sweep} sweeps"
      );
      return Ok((log_lh_time, posterior));
    }
    previous = Some(times);
    from_parents = messages;
  }
}

fn largest_time_change(previous: &NodeMap<Option<f64>>, current: &NodeMap<Option<f64>>) -> f64 {
  let span = current
    .values()
    .flatten()
    .copied()
    .fold(None, |range: Option<(f64, f64)>, time| {
      Some(range.map_or((time, time), |(low, high)| (low.min(time), high.max(time))))
    })
    .map_or(1.0, |(low, high)| (high - low).max(f64::MIN_POSITIVE));
  current
    .iter()
    .map(|(key, time)| match (previous.get(key).copied().flatten(), time) {
      (Some(before), Some(after)) => (after - before).abs() / span,
      (None, None) => 0.0,
      _ => f64::INFINITY,
    })
    .fold(0.0, f64::max)
}

pub(crate) const CLOCK_BRANCH_LENGTH_DAMPING: f64 = 0.5;

pub(crate) const CLOCK_BRANCH_LENGTH_UNDAMPED: f64 = 1.0;

pub(crate) fn blended_clock_branch_lengths(
  graph: &Graph,
  clock_rate: f64,
  damping: f64,
  previous_lengths: &EdgeMap<f64>,
  node_times: &NodeTimes,
  gammas: &EdgeMap<f64>,
  log: &dyn LogSink,
) -> EdgeMap<f64> {
  let committed: Vec<(GraphEdgeKey, f64, bool)> = graph
    .get_edges()
    .filter_map(|edge| {
      let key = edge.key();
      let parent_time = node_times[&edge.source()]?;
      let child_time = node_times[&edge.target()]?;
      let fresh = clock_rate * gammas[&key] * (child_time - parent_time).max(0.0);
      let value = match previous_lengths.get(key) {
        Some(previous) => (1.0 - damping) * previous + damping * fresh,
        None => fresh,
      };

      Some((key, value, runs_backwards(parent_time, child_time)))
    })
    .collect();

  let mut clock_branch_lengths: EdgeMap<f64> = graph
    .get_edges()
    .filter_map(|edge| {
      let key = edge.key();
      previous_lengths.get(key).map(|length| (key, *length))
    })
    .collect();
  let mut inverted = 0_usize;
  for (key, value, is_inverted) in committed {
    clock_branch_lengths.insert(key, value);
    inverted += usize::from(is_inverted);
  }

  if inverted > 0 {
    progress_warn!(
      log,
      "Timetree: {inverted} branch(es) run backwards in time, i.e. the child is dated before its \
       parent. Their clock branch lengths were committed as zero. This is expected only where an \
       observed leaf date or an exact internal-node date conflicts with the fitted clock, since the \
       forward pass clamps the other internal nodes to their parent but leaves exact dates as given."
    );
  }
  clock_branch_lengths
}

#[expect(
  clippy::too_many_arguments,
  reason = "the tree, reconstruction, per-edge rate multipliers, clock rate, indel policy and grid limit are independent inputs of one time-inference pass"
)]
fn compute_branch_distributions_marginal_mode(
  graph: &Graph,
  partitions: &PartitionSet,
  branch_lengths: &EdgeMap<Option<f64>>,
  gammas: &EdgeMap<f64>,
  clock_rate: f64,
  indel_policy: IndelPolicy,
  max_grid_points: MaxGridPoints,
  log: &dyn LogSink,
) -> Result<EdgeMap<BranchLikelihood>, Report> {
  let total_sites = partitions.total_length();
  let one_mutation = one_mutation(total_sites);

  let indels = indel_policy.edge_indels(graph, partitions, branch_lengths)?;

  let partition_count = partitions.len();
  progress_info!(
    log,
    "Computing branch distributions from {partition_count} partition(s) with {total_sites} total sites"
  );
  debug!("One mutation = {one_mutation:.6e} substitutions/site");
  let indel_rate = indels.rate();
  debug!("Indel rate = {indel_rate:.6e} indel events per unit of branch length, over all {total_sites} sites");

  graph
    .get_edges()
    .collect::<Vec<_>>()
    .into_par_iter()
    .map(|edge_ref| -> Result<(GraphEdgeKey, BranchLikelihood), Report> {
      let edge_key = edge_ref.key();
      let child = edge_ref.target();
      let branch_length = branch_lengths[&edge_key].unwrap_or(one_mutation);
      let gamma = gammas[&edge_key];

      debug!("Edge {edge_key:?}: input branch_length = {branch_length:.6e}, gamma = {gamma:.4}");

      let distribution = partitions
        .with_edge(edge_key, |contributions| {
          compute_branch_length_distribution(
            contributions,
            indels.term(edge_key),
            branch_length,
            one_mutation,
            GRID_POINTS,
            clock_rate * gamma,
            max_grid_points,
          )
        })
        .wrap_grid_request(|| GridRequest::new(GridOperation::BranchDistribution(child), []))?;

      let time_length = distribution.likely_time()?;
      if let Some(likely_time) = time_length {
        debug!("Edge {edge_key:?}: distribution peak at time = {likely_time:.6e}");
      }

      let branch = BranchLikelihood {
        distribution: Some(distribution),
        time_length,
      };
      Ok((edge_key, branch))
    })
    .collect()
}

pub(super) fn create_branch_distributions_input_mode(
  graph: &Graph,
  model: InputBranchModel,
  branch_lengths: &EdgeMap<Option<f64>>,
  gammas: &EdgeMap<f64>,
  clock_rate: f64,
  max_grid_points: MaxGridPoints,
) -> Result<EdgeMap<BranchLikelihood>, Report> {
  graph
    .get_edges()
    .collect::<Vec<_>>()
    .into_par_iter()
    .map(|edge_ref| -> Result<(GraphEdgeKey, BranchLikelihood), Report> {
      let key = edge_ref.key();
      let Some(branch_length) = branch_lengths[&key] else {
        let branch = BranchLikelihood {
          distribution: None,
          time_length: None,
        };
        return Ok((key, branch));
      };
      let branch_rate = clock_rate * gammas[&key];
      let distribution = model
        .likelihood(branch_length)
        .distribution(branch_rate, max_grid_points)
        .wrap_grid_request(|| GridRequest::new(GridOperation::BranchDistribution(edge_ref.target()), []))?;
      let branch = BranchLikelihood {
        distribution: Some(distribution),
        time_length: Some(branch_length / branch_rate),
      };
      Ok((key, branch))
    })
    .collect()
}

pub(crate) fn timetree_branch_lengths(
  graph: &Graph,
  branch_lengths: &EdgeMap<Option<f64>>,
  clock_branch_lengths: &EdgeMap<f64>,
) -> EdgeMap<f64> {
  graph
    .get_edges()
    .map(|edge| {
      let key = edge.key();
      let branch_length = clock_branch_lengths
        .get(key)
        .copied()
        .or_else(|| branch_lengths[&key])
        .unwrap_or(0.0);
      (key, branch_length)
    })
    .collect()
}
