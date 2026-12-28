use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::Cancel;
use crate::clock::clock_filter::{ClockFilterResult, clock_filter};
use crate::clock::clock_regression::ClockFit;
use crate::clock::clock_state::ClockInputs;
use crate::clock::date_constraints::DateConstraints;
use crate::optimize::dispatch::optimize_edge_lengths;
use crate::optimize::indel::IndelPolicy;
use crate::optimize::iteration::apply_damping;
use crate::optimize::params::BranchOptMethod;
use crate::optimize::partition_rates::update_partition_rates;
use crate::optimize::solver_outcome::ConvergenceSummary;
use crate::optimize::topology::collapse::{CollapsedShortEdges, collapse_short_internal_edges};
use crate::partition::set::PartitionSet;
use crate::progress::{LogSink, StageSink};
use crate::progress_info;
use crate::reroot::params::{RerootMethod, RerootParams, RerootSpec};
use crate::timetree::branch_model::BranchModel;
use crate::timetree::inference::result::given_times;
use crate::timetree::init::{GaussianRateTree, StartRateFloor, clock_fit_or_gaussian_rate};
use crate::timetree::optimization::outliers::report_outliers;
use crate::timetree::optimization::reroot::{RerootFitParams, RerootedTree, reroot_tree};
use crate::timetree::params::{TimetreeContext, TimetreeParams};
use eyre::{Report, WrapErr};
use std::collections::BTreeSet;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_utils::fmt::string::counted;

const TIMETREE_PRE_STEP_DAMPING: f64 = 0.75;

pub(crate) fn run_pre_loop(
  inputs: &PreLoopInputs<'_>,
  state: PreLoopState,
  input_reconstruction: Option<PartitionSet>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<PreLoopState, Report> {
  let params = inputs.params;
  let mut convergence = ConvergenceSummary::default();
  let state = reroot_before_filter(inputs, state, input_reconstruction, &mut convergence, cancel, log)?;
  let state = match &inputs.outliers {
    ClockOutliers::Filter if params.clock_filter > 0.0 => filter_clock_outliers(inputs, state, log)?,
    ClockOutliers::Filter => state,
    ClockOutliers::Given(outliers) => PreLoopState {
      outliers: outliers.clone(),
      ..state
    },
  };
  let state = if !inputs.has_alignment {
    state
  } else if matches!(state.branch_model, BranchModel::Input(_)) {
    progress_info!(log, "Using input branch lengths for timetree inference");
    state
  } else {
    let state = ml_optimize(state, params, "post-reroot", &mut convergence, cancel, log)?;
    collapse_short_branches(inputs, state, None, "post-reroot", cancel, log)?
  };
  convergence.report(BranchOptMethod::Brent, log);
  cancel.check()?;
  stages.report("Initial timetree inference", 0.2, "");
  let label = format!("{} (post-ancestral)", step_label(params.reroot_spec.as_ref(), "Reroot"));
  progress_info!(log, "{label}");
  reroot(
    inputs,
    params.reroot_spec.as_ref(),
    &label,
    state,
    RerootOutliers::Filtered,
    cancel,
    log,
  )
  .wrap_err_with(|| format!("{label} failed"))
}

pub(crate) fn find_clock_outliers(
  inputs: &PreLoopInputs<'_>,
  state: PreLoopState,
  input_reconstruction: Option<PartitionSet>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<BTreeSet<GraphNodeKey>, Report> {
  let mut convergence = ConvergenceSummary::default();
  let state = reroot_before_filter(inputs, state, input_reconstruction, &mut convergence, cancel, log)?;
  convergence.report(BranchOptMethod::Brent, log);
  Ok(filter_clock_outliers(inputs, state, log)?.outliers)
}

fn reroot_before_filter(
  inputs: &PreLoopInputs<'_>,
  state: PreLoopState,
  input_reconstruction: Option<PartitionSet>,
  convergence: &mut ConvergenceSummary,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PreLoopState, Report> {
  let params = inputs.params;
  let state = if inputs.has_alignment {
    let state = ml_optimize(state, params, "pre-reroot", convergence, cancel, log)?;
    collapse_short_branches(inputs, state, input_reconstruction, "pre-reroot", cancel, log)?
  } else {
    state
  };
  let label = format!(
    "{} (pre-ancestral)",
    step_label(params.reroot_spec.as_ref(), "First reroot")
  );
  progress_info!(log, "{label}");
  reroot(
    inputs,
    params.reroot_spec.as_ref(),
    &label,
    state,
    RerootOutliers::None,
    cancel,
    log,
  )
  .wrap_err_with(|| format!("{label} failed"))
}

fn ml_optimize(
  state: PreLoopState,
  params: &TimetreeParams,
  label: &str,
  convergence: &mut ConvergenceSummary,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PreLoopState, Report> {
  let BranchModel::Marginal(partitions) = state.branch_model else {
    return Ok(state);
  };
  progress_info!(log, "### ML branch-length optimization ({label})");
  let (partitions, _) =
    partitions.marginal_update(&state.graph, &branch_lengths_or_zero(&state.branch_lengths), cancel)?;
  let mut branch_lengths = optimize_branch_lengths(
    &state.graph,
    &partitions,
    state.branch_lengths,
    params.indel_policy,
    &state.names,
    convergence,
    cancel,
  )
  .wrap_err_with(|| format!("ML branch-length optimization ({label}) failed"))?;
  let partitions = update_partition_rates(
    &state.graph,
    partitions,
    params.partition_rates,
    &mut branch_lengths,
    None,
    cancel,
    log,
  )
  .wrap_err_with(|| format!("Relative rate estimation ({label}) failed"))?;
  let (partitions, _) = partitions.marginal_update(&state.graph, &branch_lengths_or_zero(&branch_lengths), cancel)?;
  Ok(PreLoopState {
    branch_model: BranchModel::Marginal(partitions),
    branch_lengths,
    ..state
  })
}

fn collapse_short_branches(
  inputs: &PreLoopInputs<'_>,
  state: PreLoopState,
  input_reconstruction: Option<PartitionSet>,
  label: &str,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PreLoopState, Report> {
  if !inputs.params.collapse_short_branches {
    return Ok(state);
  }
  let date_constraints = &inputs.context.date_constraints;
  let PreLoopState {
    mut graph,
    mut branch_lengths,
    branch_model,
    ..
  } = state;
  let branch_model = match (branch_model, input_reconstruction) {
    (BranchModel::Marginal(partitions), _) => {
      let CollapsedShortEdges { partitions, count, .. } = collapse_and_report(
        &mut graph,
        partitions,
        &mut branch_lengths,
        date_constraints,
        label,
        log,
      )?;
      let partitions = if count == 0 {
        partitions
      } else {
        partitions
          .marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), cancel)
          .wrap_err_with(|| format!("Marginal update after the collapse of short branches ({label}) failed"))?
          .0
      };
      BranchModel::Marginal(partitions)
    },
    (model @ BranchModel::Input(_), Some(reconstruction)) => {
      let (reconstruction, _) = reconstruction
        .marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), cancel)
        .wrap_err("Ancestral reconstruction on the input branch lengths failed")?;
      collapse_and_report(
        &mut graph,
        reconstruction,
        &mut branch_lengths,
        date_constraints,
        label,
        log,
      )?;
      model
    },
    (model @ BranchModel::Input(_), None) => model,
  };
  Ok(PreLoopState {
    graph,
    branch_lengths,
    branch_model,
    ..state
  })
}

fn collapse_and_report(
  graph: &mut Graph,
  partitions: PartitionSet,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  date_constraints: &DateConstraints,
  label: &str,
  log: &dyn LogSink,
) -> Result<CollapsedShortEdges, Report> {
  let collapsed = collapse_short_internal_edges(graph, partitions, branch_lengths, |node_key| {
    date_constraints.date_constraint(node_key).is_some()
  })
  .wrap_err_with(|| format!("Collapse of short branches ({label}) failed"))?;
  progress_info!(
    log,
    "Collapsed {} shorter than {:.3e} without a state change ({label})",
    counted(collapsed.count, "internal edge"),
    collapsed.threshold
  );
  Ok(collapsed)
}

fn reroot(
  inputs: &PreLoopInputs<'_>,
  spec: Option<&RerootSpec>,
  label: &str,
  state: PreLoopState,
  outliers: RerootOutliers,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PreLoopState, Report> {
  let params = inputs.params;
  let PreLoopState {
    graph,
    mut names,
    branch_lengths,
    branch_model,
    outliers: filtered_outliers,
    ..
  } = state;
  let reroot_params = spec
    .filter(|spec| spec.uses_dates())
    .map(|spec| RerootParams::new(spec.clone(), !params.allow_negative_rate));
  let no_outliers = BTreeSet::new();
  let outliers = match outliers {
    RerootOutliers::None => &no_outliers,
    RerootOutliers::Filtered => &filtered_outliers,
  };
  let RerootedTree {
    graph,
    branch_lengths,
    branch_model,
    fit,
  } = reroot_tree(
    graph,
    branch_lengths,
    branch_model,
    &inputs.context.date_constraints,
    &RerootFitParams {
      outliers,
      clock_rate: params.clock_rate,
      reroot_params: reroot_params.as_ref(),
    },
    &mut names,
    cancel,
    log,
  )?;
  let clock_fit = match spec {
    Some(RerootSpec::Method(RerootMethod::LeastSquares)) => fit.into_clock_fit()?,
    None
    | Some(
      RerootSpec::Method(RerootMethod::MinDev | RerootMethod::Midpoint | RerootMethod::Oldest) | RerootSpec::Tips(_),
    ) => {
      let floor = StartRateFloor::of_fit(&fit);
      clock_fit_or_gaussian_rate(
        fit,
        floor,
        label,
        &GaussianRateTree {
          graph: &graph,
          branch_lengths: &branch_lengths,
          context: inputs.context,
          outliers,
        },
        log,
      )?
    },
  };
  Ok(PreLoopState {
    graph,
    names,
    branch_lengths,
    branch_model,
    clock_fit,
    outliers: filtered_outliers,
  })
}

fn step_label(spec: Option<&RerootSpec>, reroot: &'static str) -> &'static str {
  match spec {
    Some(spec) if spec.uses_dates() => reroot,
    Some(_) => "Clock refit on the root of the date-free method",
    None => "Clock refit on the kept root",
  }
}

#[derive(Clone, Copy)]
enum RerootOutliers {
  None,
  Filtered,
}

fn filter_clock_outliers(
  inputs: &PreLoopInputs<'_>,
  state: PreLoopState,
  log: &dyn LogSink,
) -> Result<PreLoopState, Report> {
  let graph = &state.graph;
  let given_dates = given_times(graph, &inputs.context.date_constraints)?;
  let clock_inputs = ClockInputs::from_times(graph, &given_dates);
  let ClockFilterResult {
    outliers,
    divergences,
    iqd,
  } = clock_filter(
    graph,
    &clock_inputs,
    &state.clock_fit.model,
    &state.branch_lengths,
    inputs.params.clock_filter,
    log,
  )?;
  report_outliers(
    graph,
    &outliers,
    &divergences,
    &state.clock_fit.model,
    iqd,
    &given_dates,
    &state.names,
    log,
  );
  Ok(PreLoopState { outliers, ..state })
}

pub(crate) struct PreLoopInputs<'a> {
  pub params: &'a TimetreeParams,
  pub context: &'a TimetreeContext,
  pub has_alignment: bool,
  pub outliers: ClockOutliers,
}

pub(crate) enum ClockOutliers {
  Filter,
  Given(BTreeSet<GraphNodeKey>),
}

pub(crate) struct PreLoopState {
  pub graph: Graph,
  pub names: NodeNames,
  pub branch_lengths: EdgeMap<Option<f64>>,
  pub branch_model: BranchModel,
  pub clock_fit: ClockFit,
  pub outliers: BTreeSet<GraphNodeKey>,
}

impl PreLoopState {
  pub(crate) fn new(
    graph: Graph,
    names: NodeNames,
    branch_lengths: EdgeMap<Option<f64>>,
    branch_model: BranchModel,
    clock_fit: ClockFit,
  ) -> Self {
    Self {
      graph,
      names,
      branch_lengths,
      branch_model,
      clock_fit,
      outliers: BTreeSet::new(),
    }
  }
}

fn optimize_branch_lengths(
  graph: &Graph,
  partitions: &PartitionSet,
  branch_lengths: EdgeMap<Option<f64>>,
  indel_policy: IndelPolicy,
  names: &NodeNames,
  convergence: &mut ConvergenceSummary,
  cancel: &dyn Cancel,
) -> Result<EdgeMap<Option<f64>>, Report> {
  let old_branch_lengths = branch_lengths;
  let mut branch_lengths = old_branch_lengths.clone();

  let indels = indel_policy.edge_indels(graph, partitions, &branch_lengths)?;
  let unconverged = optimize_edge_lengths(
    graph,
    partitions.total_length(),
    partitions,
    &indels,
    BranchOptMethod::Brent,
    &mut branch_lengths,
    cancel,
  )?;
  convergence.record(&unconverged, graph, names);

  apply_damping(&mut branch_lengths, &old_branch_lengths, TIMETREE_PRE_STEP_DAMPING, 0);
  Ok(branch_lengths)
}
