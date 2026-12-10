use crate::alphabet::alphabet::AlphabetName;
use crate::branch_lengths::branch_length_or_zero;
use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::Cancel;
use crate::clock::clock_model::ClockModel;
use crate::clock::clock_regression::{ClockFit, ClockFitParams, ClockTree};
use crate::clock::clock_set::ClockSet;
use crate::clock::date_constraints::{DateConstraints, load_date_constraints};
use crate::clock::divergence::root_to_node_divergences;
use crate::clock::prune_tips::remove_tips;
use crate::clock::rtt::{ClockDateSource, ClockRegressionResult, clock_fit_regression_results};
use crate::coalescent::mean_field::CoalescentPrior;
use crate::coalescent::population_size::effective_population_size;
use crate::error::OperationError;
use crate::gtr::get_gtr::{GtrModel, GtrModelName};
use crate::optimize::partition_models::ModelUpdate;
use crate::optimize::partition_rates::fix_equal_rates;
use crate::partition::alignment_sequences::{ImputedReconstruction, StreamOptions, stream_alignment_sequences};
use crate::partition::create::Representation;
use crate::partition::result::{AlignmentOutcome, AlignmentResult, PartitionResult, alignment_results};
use crate::partition::set::{PartitionSet, build_partition_set};
use crate::partition::share::ShareGroup;
use crate::partition::split::{AlignmentInfo, SequenceInput, SplitInput};
use crate::progress::{LogSink, StageSink};
use crate::reroot::params::RerootParams;
use crate::seq::sink::{SeqSink, SeqStream};
use crate::timetree::branch_model::BranchModel;
use crate::timetree::coalescent::CoalescentOutput;
use crate::timetree::coalescent_timescale::{CoalescentSetup, build_coalescent_output};
use crate::timetree::confidence::{
  NodeConfidenceInterval, RateSusceptibility, compute_rate_susceptibility, determine_rate_std,
  extract_confidence_intervals,
};
use crate::timetree::convergence::optimizer::TraceSink;
use crate::timetree::dates_outside_input::dates_outside_input_dates;
use crate::timetree::inference::input_branch_length::{
  FittedPartition, InputBranchSetup, InputModelFit, input_branch_model,
};
use crate::timetree::inference::result::date_branch_lengths;
use crate::timetree::init::{
  GaussianRateTree, StartRateFloor, clock_fit_or_gaussian_rate, initialize, timetree_gaussian_clock,
};
use crate::timetree::optimization::reroot::{DatedFit, reroot_and_fit_to_dates};
use crate::timetree::params::{BranchLengthMode, TimetreeContext, TimetreeParams};
use crate::timetree::pre_loop::{ClockOutliers, PreLoopInputs, PreLoopState, find_clock_outliers, run_pre_loop};
use crate::timetree::refinement_loop::run_refinement_loop;
use crate::timetree::round::{RoundInputs, RoundState, final_marginal_round, infer_final_times};
use crate::{progress_info, progress_warn};
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use log::debug;
use std::collections::BTreeSet;
use std::mem;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_ops::FftPlans;
use treetime_primitives::date::DateConstraint;
use treetime_utils::make_report;

pub fn run(
  params: &TimetreeParams,
  input: TimetreeInput,
  trace_sink: Option<&mut dyn TraceSink>,
  seq_sink: Option<&mut dyn SeqSink>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<TimetreeOutput, OperationError> {
  progress_info!(log, "# TreeTime Timetree Estimation");
  validate_params(params, seq_sink.is_some())?;
  let (input, outliers) = if params.prune_tips.is_active() {
    prune_tips(params, input, cancel, log)?
  } else {
    (input, ClockOutliers::Filter)
  };
  let TimetreeInput {
    graph,
    sequences,
    dates,
    branch_lengths,
    mut names,
  } = input;
  let context = prepare_inputs(params, &graph, &sequences, dates.as_ref(), log)?;

  cancel.check().map_err(OperationError::classify)?;
  stages.report("Clock regression", 0.1, "");
  let (graph, branch_lengths, clock_fit) =
    estimate_initial_clock(params, &context, graph, &mut names, branch_lengths, log)
      .map_err(OperationError::classify)?;
  let has_alignment = matches!(sequences, TimetreeSequences::Alignments(_));
  let BranchModelSetup {
    alignments,
    model_names,
    share_groups,
    branch_model,
    input_models,
    input_reconstruction,
  } = initialize_branch_model(params, &context, &graph, &branch_lengths, sequences, cancel, log)?;
  let model_update = ModelUpdate {
    share_groups,
    model_names: model_names.clone(),
    rates: params.partition_rates,
  };
  let pre_loop_inputs = PreLoopInputs {
    params,
    context: &context,
    has_alignment,
    outliers,
  };
  let pre_loop_state = PreLoopState::new(graph, names, branch_lengths, branch_model, clock_fit);
  let pre_loop = run_pre_loop(
    &pre_loop_inputs,
    pre_loop_state,
    input_reconstruction,
    cancel,
    stages,
    log,
  )
  .map_err(OperationError::classify)?;

  let initial = initialize(params, &context, &model_update, pre_loop, log).map_err(OperationError::classify)?;
  let round_inputs = RoundInputs {
    params,
    context: &context,
    model_update: &model_update,
    leaf_bad_branches: &initial.leaf_bad_branches,
    outliers: &initial.outliers,
  };
  let (state, mut coalescent) = run_refinement_loop(
    &round_inputs,
    initial.coalescent,
    initial.state,
    trace_sink,
    cancel,
    stages,
    log,
  )
  .map_err(OperationError::classify)?;

  cancel.check().map_err(OperationError::classify)?;
  stages.report("Postprocessing", 0.85, "");
  progress_info!(log, "### TreeTime: postprocessing");
  let state = final_clock_model(&round_inputs, state, log);
  coalescent.rescale_fixed_timescale(state.clock_model.clock_rate());
  report_coalescent_size(params, &coalescent, log);
  let final_times =
    refine_final_times(&round_inputs, &coalescent, state, cancel, log).map_err(OperationError::classify)?;
  let results = gather_results(params, &context, &coalescent, final_times).map_err(OperationError::classify)?;
  let final_inputs = FinalInputs {
    params,
    context: &context,
    alignments,
    model_names,
    input_models,
  };
  assemble_output(final_inputs, seq_sink, initial.outliers, dates, results, log)
}

fn assemble_output(
  inputs: FinalInputs<'_>,
  seq_sink: Option<&mut dyn SeqSink>,
  outliers: BTreeSet<GraphNodeKey>,
  dates: Option<NodeMap<DateConstraint>>,
  results: FinalResults,
  log: &dyn LogSink,
) -> Result<TimetreeOutput, OperationError> {
  let RoundState {
    graph,
    names,
    branch_model,
    branch_lengths,
    clock_model,
    time_inference,
    ..
  } = results.state;
  let (alignments, partitions) = final_partition_results(
    inputs,
    seq_sink.map(|sink| SeqStream::new(sink, &names)),
    &graph,
    branch_model,
    &branch_lengths,
    log,
  )?;
  let node_dates = time_inference.node_times();
  if let Some(dates) = &dates
    && let Some(warning) = dates_outside_input_dates(&graph, &names, dates, &node_dates)
  {
    log.warning(&warning);
  }
  let date_branch_lengths = date_branch_lengths(&graph, &node_dates);

  Ok(TimetreeOutput {
    clock_model,
    clock_regression: results.clock_regression,
    confidence_intervals: results.confidence_intervals,
    dates,
    alignments,
    partitions,
    coalescent: results.coalescent_output,
    branch_lengths,
    date_branch_lengths,
    node_dates,
    bad_branches: time_inference.bad_branches,
    divergences: results.divergences,
    outliers,
    names,
    graph,
  })
}

fn prune_tips(
  params: &TimetreeParams,
  input: TimetreeInput,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<(TimetreeInput, ClockOutliers), OperationError> {
  let prune = &params.prune_tips;
  if prune.undated && input.dates.is_none() {
    return Err(OperationError::InvalidParams(make_report!(
      "--prune-undated-tips removes the tips without a usable date, but the run has no dates"
    )));
  }
  let flagged = if prune.filtered {
    progress_info!(log, "## Clock filter on the full tree, to remove the flagged tips");
    let flagged = find_filtered_tips(params, &input, cancel, log)?;
    cancel.check().map_err(OperationError::classify)?;
    flagged
  } else {
    BTreeSet::new()
  };
  let TimetreeInput {
    mut graph,
    names,
    mut sequences,
    mut dates,
    mut branch_lengths,
  } = input;
  let tips = prune.split(flagged, &graph, dates.as_ref().unwrap_or(&NodeMap::new()));
  remove_tips(
    &mut graph,
    &mut branch_lengths,
    &tips,
    params.reroot_spec.as_ref(),
    &names,
    log,
  )
  .map_err(OperationError::InvalidInput)?;
  sequences.retain_nodes(&graph);
  if let Some(dates) = &mut dates {
    dates.retain(|key, _| graph.get_node(key).is_some());
  }
  progress_info!(log, "## Time inference on the tree without the removed tips");
  let input = TimetreeInput {
    graph,
    names,
    sequences,
    dates,
    branch_lengths,
  };
  let outliers = if prune.filtered {
    ClockOutliers::Given(tips.kept_flagged)
  } else {
    ClockOutliers::Filter
  };
  Ok((input, outliers))
}

fn find_filtered_tips(
  params: &TimetreeParams,
  input: &TimetreeInput,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<BTreeSet<GraphNodeKey>, OperationError> {
  let context = prepare_inputs(params, &input.graph, &input.sequences, input.dates.as_ref(), log)?;
  let mut names = input.names.clone();
  let (graph, branch_lengths, clock_fit) = estimate_initial_clock(
    params,
    &context,
    input.graph.clone(),
    &mut names,
    input.branch_lengths.clone(),
    log,
  )
  .map_err(OperationError::classify)?;
  let has_alignment = matches!(input.sequences, TimetreeSequences::Alignments(_));
  let BranchModelSetup {
    branch_model,
    input_reconstruction,
    ..
  } = initialize_branch_model(
    params,
    &context,
    &graph,
    &branch_lengths,
    input.sequences.clone(),
    cancel,
    log,
  )?;
  let inputs = PreLoopInputs {
    params,
    context: &context,
    has_alignment,
    outliers: ClockOutliers::Filter,
  };
  let state = PreLoopState::new(graph, names, branch_lengths, branch_model, clock_fit);
  find_clock_outliers(&inputs, state, input_reconstruction, cancel, log).map_err(OperationError::classify)
}

pub struct TimetreeInput {
  pub graph: Graph,
  pub names: NodeNames,
  pub sequences: TimetreeSequences,
  pub dates: Option<NodeMap<DateConstraint>>,
  pub branch_lengths: EdgeMap<Option<f64>>,
}

pub struct TimetreeOutput {
  pub graph: Graph,
  pub names: NodeNames,
  pub node_dates: NodeMap<Option<f64>>,
  pub divergences: NodeMap<f64>,
  pub outliers: BTreeSet<GraphNodeKey>,
  pub bad_branches: NodeMap<bool>,
  pub branch_lengths: EdgeMap<Option<f64>>,
  pub date_branch_lengths: EdgeMap<Option<f64>>,
  pub clock_model: ClockModel,
  pub clock_regression: Vec<ClockRegressionResult>,
  pub confidence_intervals: Option<Vec<NodeConfidenceInterval>>,
  pub alignments: Vec<AlignmentResult>,
  pub partitions: Vec<PartitionResult>,
  pub coalescent: Option<CoalescentOutput>,
  pub dates: Option<NodeMap<DateConstraint>>,
}

fn validate_params(params: &TimetreeParams, has_seq_sink: bool) -> Result<(), OperationError> {
  if params.prune_tips.filtered && params.clock_filter <= 0.0 {
    return Err(OperationError::InvalidParams(make_report!(
      "--prune-filtered-tips removes the tips that the clock filter flags; set --clock-filter above 0"
    )));
  }
  if has_seq_sink && params.branch_length_mode == BranchLengthMode::Input {
    return Err(OperationError::InvalidParams(make_report!(
      "Reconstructed sequence output requires ancestral reconstruction; \
       incompatible with --branch-length-mode=input"
    )));
  }
  if has_seq_sink && !params.sequence_outputs_requested {
    return Err(OperationError::InvalidParams(make_report!(
      "A sequence sink was passed, but the parameters request no sequence outputs"
    )));
  }
  Ok(())
}

fn prepare_inputs(
  params: &TimetreeParams,
  graph: &Graph,
  sequences: &TimetreeSequences,
  dates: Option<&NodeMap<DateConstraint>>,
  log: &dyn LogSink,
) -> Result<TimetreeContext, OperationError> {
  debug!(
    "Branch length mode: {:?}, Keep root: {}",
    params.branch_length_mode,
    params.reroot_spec.is_none()
  );

  let sequence_length = match sequences {
    TimetreeSequences::Alignments(input) if !input.is_empty() => input.total_length(),
    _ if params.branch_length_mode == BranchLengthMode::Marginal => {
      return Err(OperationError::InvalidInput(make_report!(
        "Alignment required for marginal reconstruction"
      )));
    },
    TimetreeSequences::Alignments(_) => {
      return Err(OperationError::InvalidInput(make_report!(
        "The sequence input of the time inference has no alignment"
      )));
    },
    TimetreeSequences::Length(SequenceLength { length, .. }) => {
      length.filter(|&length| length > 0).ok_or_else(|| {
        OperationError::InvalidParams(make_report!(
          "--sequence-length is required without an alignment: the time inference needs the sequence length"
        ))
      })?
    },
  };

  let date_constraints = if let Some(dates) = dates {
    load_date_constraints(dates, graph, log)
      .wrap_err("Failed to load date constraints")
      .map_err(OperationError::InvalidInput)?
  } else {
    DateConstraints::default()
  };

  Ok(TimetreeContext {
    streams_sequences: params.sequence_outputs_requested && params.branch_length_mode == BranchLengthMode::Marginal,
    date_constraints,
    sequence_length,
    fft_plans: FftPlans::new(),
  })
}

fn estimate_initial_clock(
  params: &TimetreeParams,
  context: &TimetreeContext,
  graph: Graph,
  names: &mut NodeNames,
  branch_lengths: EdgeMap<Option<f64>>,
  log: &dyn LogSink,
) -> Result<(Graph, EdgeMap<Option<f64>>, ClockFit), Report> {
  let reroot_params = params
    .reroot_spec
    .as_ref()
    .map(|spec| RerootParams::new(spec.clone(), !params.allow_negative_rate));
  let fit = ClockFitParams {
    outliers: &BTreeSet::new(),
    clock_rate: params.clock_rate,
  };
  let DatedFit {
    tree: ClockTree {
      graph, branch_lengths, ..
    },
    fit,
    ..
  } = reroot_and_fit_to_dates(
    graph,
    branch_lengths,
    &context.date_constraints,
    reroot_params.as_ref(),
    &fit,
    names,
    log,
  )
  .wrap_err("Failed to infer clock model")?;
  let floor = StartRateFloor::of_fit(&fit);
  let clock_fit = clock_fit_or_gaussian_rate(
    fit,
    floor,
    "Clock regression",
    &GaussianRateTree {
      graph: &graph,
      branch_lengths: &branch_lengths,
      context,
      outliers: &BTreeSet::new(),
    },
    log,
  )?;
  Ok((graph, branch_lengths, clock_fit))
}

fn initialize_branch_model(
  params: &TimetreeParams,
  context: &TimetreeContext,
  graph: &Graph,
  branch_lengths: &EdgeMap<Option<f64>>,
  sequences: TimetreeSequences,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<BranchModelSetup, OperationError> {
  let representation = Representation::resolve(params.dense);
  match params.branch_length_mode {
    BranchLengthMode::Input => {
      progress_info!(log, "Branch length mode: Input - using tree branch lengths");
      let InputBranchSetup { model, fit } = input_branch_model(
        context.sequence_length,
        graph,
        branch_lengths,
        sequences,
        representation,
        cancel,
        log,
      )
      .map_err(OperationError::classify)?;
      let branch_model = BranchModel::Input(model);
      Ok(match fit {
        Some(InputModelFit {
          alignments,
          model_names,
          share_groups,
          models,
          reconstruction,
        }) => BranchModelSetup {
          alignments,
          model_names,
          share_groups,
          branch_model,
          input_models: models,
          input_reconstruction: Some(reconstruction),
        },
        None => BranchModelSetup {
          alignments: vec![],
          model_names: vec![],
          share_groups: vec![],
          branch_model,
          input_models: vec![],
          input_reconstruction: None,
        },
      })
    },
    BranchLengthMode::Marginal => {
      progress_info!(
        log,
        "Branch length mode: Marginal - initializing partitions from alignment"
      );
      let TimetreeSequences::Alignments(input) = sequences else {
        return Err(OperationError::InvalidInput(make_report!(
          "Alignment required for marginal reconstruction"
        )));
      };
      let split = input.split().map_err(OperationError::classify)?;
      let model_names = split.model_names();
      let SplitInput {
        alignments,
        partitions,
        share_groups,
      } = split;
      let partitions = build_partition_set(
        representation,
        graph,
        partitions,
        &share_groups,
        &branch_lengths_or_zero(branch_lengths),
        cancel,
        log,
      )
      .map_err(OperationError::classify)?;
      let mut partitions = fix_equal_rates(graph, partitions, params.partition_rates, branch_lengths, cancel)
        .map_err(OperationError::classify)?;
      for sparse in partitions.sparse_mut() {
        sparse.partition.impute_missing_data = params.impute_missing_data && params.sequence_outputs_requested;
      }
      Ok(BranchModelSetup {
        alignments,
        model_names,
        share_groups,
        branch_model: BranchModel::Marginal(partitions),
        input_models: vec![],
        input_reconstruction: None,
      })
    },
  }
}

struct BranchModelSetup {
  alignments: Vec<AlignmentInfo>,
  model_names: Vec<GtrModelName>,
  share_groups: Vec<ShareGroup>,
  branch_model: BranchModel,
  input_models: Vec<FittedPartition>,
  input_reconstruction: Option<PartitionSet>,
}

#[derive(Clone)]
pub enum TimetreeSequences {
  Alignments(SequenceInput),
  Length(SequenceLength),
}

impl TimetreeSequences {
  fn retain_nodes(&mut self, graph: &Graph) {
    if let Self::Alignments(input) = self {
      for source in &mut input.alignments {
        source.nodes.retain(|key, _| graph.get_node(key).is_some());
      }
    }
  }
}

#[derive(Clone)]
pub struct SequenceLength {
  pub length: Option<usize>,
  pub model: GtrModel,
  pub alphabet: Option<AlphabetName>,
}

fn report_coalescent_size(params: &TimetreeParams, coalescent: &CoalescentSetup, log: &dyn LogSink) {
  let (Some(_), Some(lineages)) = (coalescent.mode.output_mode(), &coalescent.lineages) else {
    return;
  };
  let tc_values = lineages.timescale.schedule.values();
  progress_info!(
    log,
    "Coalescent effective population size (gen_per_year={:.4}, {} segment(s)):",
    params.gen_per_year,
    tc_values.len()
  );
  for (i, &tc) in tc_values.iter().enumerate() {
    progress_info!(
      log,
      "  segment {i}: Tc = {tc:.6e}  N_e = {:.6e}",
      effective_population_size(tc, params.gen_per_year)
    );
  }
}

fn final_clock_model(inputs: &RoundInputs<'_>, state: RoundState, log: &dyn LogSink) -> RoundState {
  if inputs.params.clock_rate.is_some() {
    return state;
  }
  let rate_std = timetree_gaussian_clock(inputs, &state, log).and_then(|clock| clock.rate_std);
  RoundState {
    clock_model: state
      .clock_model
      .estimated_at_rate(&ClockSet::from_points(&state.clock_points), rate_std),
    ..state
  }
}

fn refine_final_times(
  inputs: &RoundInputs<'_>,
  coalescent: &CoalescentSetup,
  state: RoundState,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<FinalTimes, Report> {
  let params = inputs.params;
  let rate_std = if params.confidence {
    let rate_std = determine_rate_std(params.clock_std_dev, state.clock_model.rate_std())?;
    if rate_std.is_none() {
      progress_warn!(
        log,
        "Date intervals leave out the rate uncertainty: a fixed rate needs --clock-std-dev, and the Gaussian \
         approximation gave none for the estimated rate."
      );
    }
    rate_std
  } else {
    None
  };

  let final_model = match &coalescent.lineages {
    Some(lineages) if coalescent.prior_wanted() => Some(CoalescentPrior::new(
      &lineages.expectation,
      &lineages.timescale.schedule,
    )?),
    _ => None,
  };
  let final_prior = final_model.as_ref();

  let (central, rate_susceptibility_dates) = if let Some(rate_std) = rate_std {
    progress_info!(log, "### Rate susceptibility analysis (rate_std={rate_std:.6e})");
    let RateSusceptibility { dates, central } =
      compute_rate_susceptibility(&state.time_inference_inputs(inputs), final_prior, rate_std, log)
        .wrap_err("Rate susceptibility analysis failed")?;
    (Some(central), dates)
  } else {
    (None, NodeMap::new())
  };

  let (state, time_inference) = if let Some(central) = central {
    (state, central)
  } else {
    let mut state = state;
    drop(mem::take(&mut state.time_inference));
    let time_inference = infer_final_times(inputs, final_prior, &state, log)?;
    (state, time_inference)
  };
  if state.branch_model.is_marginal() {
    progress_info!(log, "### Final round: marginal reconstruction on the final dates");
  }
  let state = final_marginal_round(time_inference, state, cancel, log)?;

  Ok(FinalTimes {
    state,
    rate_susceptibility_dates,
  })
}

fn gather_results(
  params: &TimetreeParams,
  context: &TimetreeContext,
  coalescent: &CoalescentSetup,
  final_times: FinalTimes,
) -> Result<FinalResults, Report> {
  let FinalTimes {
    state,
    rate_susceptibility_dates,
  } = final_times;

  let confidence_intervals = params
    .confidence
    .then(|| {
      extract_confidence_intervals(
        &state.graph,
        &state.time_inference,
        &rate_susceptibility_dates,
        &state.names,
      )
    })
    .transpose()?;

  let coalescent_output = match &coalescent.lineages {
    Some(lineages) => build_coalescent_output(
      coalescent.mode,
      &lineages.timescale,
      params.gen_per_year,
      &coalescent.skyline_params,
    )?,
    None => None,
  };

  let divergences = root_to_node_divergences(&state.graph, |edge_key| {
    branch_length_or_zero(&state.branch_lengths, edge_key)
  })?;
  let clock_regression = clock_fit_regression_results(&state.clock_model, &state.clock_points, &state.names, |key| {
    if context.date_constraints.date_constraint(key).is_some() {
      ClockDateSource::Input
    } else {
      ClockDateSource::Inferred
    }
  });

  Ok(FinalResults {
    state,
    confidence_intervals,
    coalescent_output,
    divergences,
    clock_regression,
  })
}

struct FinalTimes {
  state: RoundState,
  rate_susceptibility_dates: NodeMap<[f64; 3]>,
}

struct FinalResults {
  state: RoundState,
  confidence_intervals: Option<Vec<NodeConfidenceInterval>>,
  coalescent_output: Option<CoalescentOutput>,
  divergences: NodeMap<f64>,
  clock_regression: Vec<ClockRegressionResult>,
}

fn final_partition_results(
  inputs: FinalInputs<'_>,
  mut seq_stream: Option<SeqStream<'_>>,
  graph: &Graph,
  branch_model: BranchModel,
  divergence_branch_lengths: &EdgeMap<Option<f64>>,
  log: &dyn LogSink,
) -> Result<(Vec<AlignmentResult>, Vec<PartitionResult>), OperationError> {
  let FinalInputs {
    params,
    context,
    alignments,
    model_names,
    input_models,
  } = inputs;
  let BranchModel::Marginal(partitions) = branch_model else {
    if params.include_leaves || params.impute_missing_data {
      progress_warn!(
        log,
        "Ignoring tip-state flags (--include-leaves / --impute-missing-data / --reconstruct-tip-states): \
         no ancestral reconstruction was performed under --branch-length-mode=input"
      );
    }
    return input_partition_results(alignments, model_names, input_models).map_err(OperationError::InferenceFailed);
  };
  let streams_sequences = context.streams_sequences;
  let indels = params
    .indel_policy
    .edge_indels(graph, &partitions, divergence_branch_lengths)
    .map_err(OperationError::classify)?;
  let indel_rates = indels.alignment_rates();
  let groups = partitions.alignment_groups().map_err(OperationError::InferenceFailed)?;
  let reconstructions = partitions
    .iter()
    .map(|reconstruction| ImputedReconstruction {
      reconstruction,
      impute: params.impute_missing_data,
    })
    .collect_vec();
  let stream_options = StreamOptions {
    include_leaves: params.include_leaves,
    report_unknown: params.report_ambiguous,
  };
  let outcomes = groups
    .iter()
    .map(|group| {
      let sequences = streams_sequences
        .then(|| {
          stream_alignment_sequences(
            graph,
            group,
            &group.members(&reconstructions),
            stream_options,
            seq_stream.as_mut().map(SeqStream::reborrow),
          )
        })
        .transpose()?;
      Ok(AlignmentOutcome {
        alignment: group.alignment(),
        indel_rate: indel_rates.get(&group.alignment()).copied(),
        sequences,
      })
    })
    .collect::<Result<Vec<_>, OperationError>>()?;
  let results = izip!(partitions.iter(), partitions.layouts(), model_names)
    .map(|(partition, layout, model_name)| {
      let log_lh = partition.graph_log_lh(graph).map_err(OperationError::classify)?;
      Ok(PartitionResult::new(
        &layout,
        model_name,
        Some(partition.model().clone()),
        Some(log_lh),
      ))
    })
    .collect::<Result<Vec<_>, OperationError>>()?;
  let alignments = alignment_results(alignments, outcomes).map_err(OperationError::InferenceFailed)?;
  Ok((alignments, results))
}

fn input_partition_results(
  alignments: Vec<AlignmentInfo>,
  model_names: Vec<GtrModelName>,
  models: Vec<FittedPartition>,
) -> Result<(Vec<AlignmentResult>, Vec<PartitionResult>), Report> {
  let outcomes = alignments
    .iter()
    .map(|alignment| AlignmentOutcome {
      alignment: alignment.number,
      indel_rate: None,
      sequences: None,
    })
    .collect_vec();
  let partitions = izip!(models, model_names)
    .map(|(FittedPartition { layout, model }, model_name)| PartitionResult::new(&layout, model_name, Some(model), None))
    .collect_vec();
  Ok((alignment_results(alignments, outcomes)?, partitions))
}

struct FinalInputs<'a> {
  params: &'a TimetreeParams,
  context: &'a TimetreeContext,
  alignments: Vec<AlignmentInfo>,
  model_names: Vec<GtrModelName>,
  input_models: Vec<FittedPartition>,
}
