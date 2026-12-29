use crate::branch_lengths::branch_lengths_or_zero;
use crate::branch_lengths::invalid_branch_length_descriptions;
use crate::cancel::Cancel;
use crate::optimize::dispatch::{guess_initial_branch_lengths, move_timeless_lengths, optimize_edge_lengths};
use crate::optimize::gather::{EdgeGroup, InitialGuessEvidence, series_groups};
use crate::optimize::indel::EdgeIndels;
use crate::optimize::iteration::apply_damping;
use crate::optimize::loop_history::{ConvergenceReason, TopologyHistory};
use crate::optimize::params::ExistingBranchLengths;
use crate::optimize::params::{InitialGuessMode, OptimizeLoopSettings, SprSettings, TopologyOps};
use crate::optimize::partition_rates::update_partition_rates;
use crate::optimize::solver_outcome::{ConvergenceSummary, UnconvergedEdges};
use crate::optimize::topology::collapse::{collapse_edge, collapse_short_internal_edges};
use crate::optimize::topology::merge_shared_mutations::MergeLedger;
use crate::optimize::topology::resolve_polytomy::resolve_polytomies;
use crate::optimize::trace::{OptimizeObjective, OptimizeTraceRow};
use crate::partition::marginal::sparse::alignment_indels::sparse_alignment_groups;
use crate::partition::marginal::sparse::rounds::{Refined, RoundSettings};
use crate::partition::set::PartitionSet;
use crate::progress::LogSink;
use crate::{progress_info, progress_warn};
use eyre::Report;
use itertools::Itertools;
use log::debug;
use std::collections::{BTreeMap, BTreeSet};
use std::mem;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::LogLh;
use treetime_utils::fmt::float::float_to_significant_digits;
use treetime_utils::{make_error, o};

pub(crate) fn run_optimize_loop(
  graph: &mut Graph,
  partitions: PartitionSet,
  settings: &OptimizeLoopSettings,
  branch_lengths: EdgeMap<Option<f64>>,
  names: NodeNames,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<OptimizeLoopResult, Report> {
  let OptimizeLoopSettings {
    max_iter,
    dp,
    indel_policy,
    topology_ops,
    ..
  } = *settings;
  let indels = indel_policy.edge_indels(graph, &partitions, &branch_lengths)?;
  let mut branch_lengths = branch_lengths;
  move_timeless_lengths(graph, &partitions, &indels, &mut branch_lengths)?;
  let mut state = LoopState {
    cancel,
    indels,
    branch_lengths,
    names,
    convergence: ConvergenceSummary::default(),
    ledger: MergeLedger::new(indel_policy),
    trace: Vec::with_capacity(max_iter + 2),
    history: TopologyHistory::new(dp),
  };

  let partitions = match settings.spr {
    Some(spr) => spr_refinement(graph, partitions, settings, spr, &mut state, log)?,
    None => partitions,
  };
  let (partitions, stopped_at) = final_phase(graph, partitions, settings, topology_ops, &mut state, log)?;
  let mut partitions = state.restore_best(graph, partitions, dp)?;
  let LoopState {
    mut branch_lengths,
    names,
    convergence,
    indels,
    trace,
    ..
  } = state;
  if topology_ops.collapse_short_branches && max_iter > 0 {
    partitions = collapse_short_internal_edges(graph, partitions, &mut branch_lengths, |_| false)?.partitions;
  }

  Ok(OptimizeLoopResult {
    indel_rates: indels.alignment_rates(),
    partitions,
    branch_lengths,
    names,
    trace,
    stopped_at,
    convergence,
  })
}

/// The most SPR rounds of one cycle; a cycle ends earlier at the first round that accepts nothing.
const SPR_ROUNDS_PER_CYCLE: usize = 10;

/// Cycles of SPR rounds, each followed by the branch-length and rate optimisation of the loop, on the sequence
/// likelihood alone and without other topology operations, until a cycle accepts no move or after
/// `SprSettings::max_cycles`. Leaves the best evaluated lengths and rates of the final topology, a fresh history,
/// and the indels of the requested policy counted on the final topology, with a positive length on every edge whose
/// indels need one. See `kb/proposals/spr-in-optimize.md`.
fn spr_refinement(
  graph: &mut Graph,
  partitions: PartitionSet,
  settings: &OptimizeLoopSettings,
  spr: SprSettings,
  state: &mut LoopState<'_>,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  if settings.max_iter == 0 {
    progress_warn!(log, "SPR refinement skipped: the iteration limit is 0");
    return Ok(partitions);
  }
  check_spr_supported(graph, &partitions)?;
  state.indels = EdgeIndels::Excluded;
  let (mut partitions, _, _) = iterate(graph, partitions, settings, TopologyOps::NONE, state, log)?;
  let round_settings = RoundSettings::search(spr.radius, 0, spr.min_gain);
  let mut cycles = 0;
  let partitions = loop {
    state.cancel.check()?;
    let (settled, log_lh) = settle(graph, partitions, state)?;
    if cycles == spr.max_cycles {
      break settled;
    }
    let PartitionSet::Sparse(parts) = settled else {
      return make_error!("SPR refinement requires the sparse sequence representation");
    };
    let mut refined = Refined {
      graph: graph.clone(),
      lengths: branch_lengths_or_zero(&state.branch_lengths),
      partitions: parts,
      log_lh: log_lh.value(),
    };
    let mut moves = 0;
    for number in 0..SPR_ROUNDS_PER_CYCLE {
      state.cancel.check()?;
      let before = refined.log_lh;
      let round = refined.round(&round_settings, state.cancel)?;
      let attempts = round
        .attempts
        .iter()
        .map(|attempt| {
          format!(
            "{} moves {} -> {}",
            attempt.moves,
            float_to_significant_digits(attempt.predicted, 4),
            float_to_significant_digits(attempt.realised, 4)
          )
        })
        .join(", ");
      debug!(
        "SPR cycle {} round {}: {} candidates, {} chosen, {} accepted, gain {}, attempts [{attempts}], search {:.1?}, \
         apply {:.1?}",
        cycles + 1,
        number + 1,
        round.candidates,
        round.selection.chosen.len(),
        round.accepted.unwrap_or(0),
        float_to_significant_digits(refined.log_lh - before, 4),
        round.search_time,
        round.apply_time
      );
      let Some(accepted) = round.accepted else {
        break;
      };
      moves += accepted;
    }
    cycles += 1;
    progress_info!(
      log,
      "SPR cycle {cycles}: {moves} moves, sequence log-likelihood {:.3} -> {:.3}",
      log_lh.value(),
      refined.log_lh
    );
    if moves == 0 {
      break PartitionSet::Sparse(refined.partitions);
    }
    partitions = adopt(graph, refined, state);
    state.history.restart();
    (partitions, _, _) = iterate(graph, partitions, settings, TopologyOps::NONE, state, log)?;
  };
  state.indels = settings
    .indel_policy
    .edge_indels(graph, &partitions, &state.branch_lengths)?;
  // A move can leave an edge that carries an indel at length zero, where the indel log-likelihood is -inf: such
  // edges get the initial guess, as an input tree's would.
  guess_initial_branch_lengths(
    graph,
    &state.indels,
    &InitialGuessEvidence::gather(graph, &partitions)?,
    ExistingBranchLengths::Keep,
    &mut state.branch_lengths,
  )?;
  Ok(partitions)
}

/// SPR moves need the sparse representation and one tree that every partition shares.
fn check_spr_supported(graph: &Graph, partitions: &PartitionSet) -> Result<(), Report> {
  if matches!(partitions, PartitionSet::Dense(_)) {
    return make_error!("SPR refinement requires the sparse sequence representation");
  }
  let schedule = GraphSchedule::new(graph)?;
  if schedule.preorder().iter().any(|&key| schedule.parents(key).len() > 1) {
    return make_error!("SPR refinement needs one tree that every partition shares, not a graph with several parents");
  }
  Ok(())
}

/// The best evaluated lengths and rates of the current topology, or the current ones if none was evaluated since the
/// history last started, with one pass: the state a search starts from. The history starts afresh.
fn settle(graph: &Graph, partitions: PartitionSet, state: &mut LoopState<'_>) -> Result<(PartitionSet, LogLh), Report> {
  match state.history.restart() {
    Some(best) => best.restore(
      graph,
      partitions,
      &mut state.branch_lengths,
      &mut state.indels,
      state.cancel,
    ),
    None => partitions.marginal_update(graph, &branch_lengths_or_zero(&state.branch_lengths), state.cancel),
  }
}

/// The topology, lengths and partitions of an SPR cycle that accepted moves, with names for the nodes it added.
fn adopt(graph: &mut Graph, refined: Refined, state: &mut LoopState<'_>) -> PartitionSet {
  let before: BTreeSet<GraphNodeKey> = graph.get_nodes().map(|node| node.key()).collect();
  *graph = refined.graph;
  for node in graph.get_nodes() {
    if !before.contains(&node.key()) {
      state.names.name_new_node(node.key());
    }
  }
  state.branch_lengths = refined
    .lengths
    .iter()
    .map(|(key, &length)| (key, Some(length)))
    .collect();
  PartitionSet::Sparse(refined.partitions)
}

fn final_phase(
  graph: &mut Graph,
  partitions: PartitionSet,
  settings: &OptimizeLoopSettings,
  topology_ops: TopologyOps,
  state: &mut LoopState<'_>,
  log: &dyn LogSink,
) -> Result<(PartitionSet, Option<(usize, ConvergenceReason)>), Report> {
  let OptimizeLoopSettings { max_iter, dp, .. } = *settings;
  let (mut partitions, stopped_at, topology_changed) = iterate(graph, partitions, settings, topology_ops, state, log)?;
  state.cancel.check()?;
  if stopped_at.is_none() && max_iter > 0 {
    if topology_changed {
      (partitions, _) = evaluate(graph, partitions, state)?;
      state.cancel.check()?;
      (partitions, _) = optimize_iteration(graph, partitions, max_iter, settings, TopologyOps::NONE, state, log)?;
      state.cancel.check()?;
    }
    (partitions, _) = evaluate(graph, partitions, state)?;
  }
  log_stop(log, stopped_at, max_iter, dp);
  Ok((partitions, stopped_at))
}

fn iterate(
  graph: &mut Graph,
  mut partitions: PartitionSet,
  settings: &OptimizeLoopSettings,
  topology_ops: TopologyOps,
  state: &mut LoopState<'_>,
  log: &dyn LogSink,
) -> Result<(PartitionSet, Option<(usize, ConvergenceReason)>, bool), Report> {
  let mut topology_changed = false;
  for i in 0..settings.max_iter {
    state.cancel.check()?;
    let stop;
    (partitions, stop) = evaluate(graph, partitions, state)?;
    if let Some(reason) = stop {
      return Ok((partitions, Some((i, reason)), topology_changed));
    }
    state.cancel.check()?;
    (partitions, topology_changed) = optimize_iteration(graph, partitions, i, settings, topology_ops, state, log)?;
  }
  Ok((partitions, None, topology_changed))
}

#[derive(Clone, Debug)]
pub(crate) struct OptimizeLoopResult {
  pub partitions: PartitionSet,

  pub indel_rates: BTreeMap<usize, f64>,

  pub branch_lengths: EdgeMap<Option<f64>>,

  pub names: NodeNames,

  pub trace: Vec<OptimizeTraceRow>,

  #[cfg_attr(not(test), expect(dead_code, reason = "read only in test code"))]
  pub stopped_at: Option<(usize, ConvergenceReason)>,

  pub convergence: ConvergenceSummary,
}

fn log_stop(log: &dyn LogSink, stopped_at: Option<(usize, ConvergenceReason)>, max_iter: usize, dp: f64) {
  match stopped_at {
    Some((i, reason)) => {
      let cause = match reason {
        ConvergenceReason::Converged => format!("the log-likelihood changed by less than {dp}"),
        ConvergenceReason::Oscillating => {
          format!("the log-likelihood is within {dp} of the iteration before the previous one")
        },
        ConvergenceReason::Worsened => o!("the log-likelihood decreased"),
        ConvergenceReason::NumericalFailure => o!("the log-likelihood is not finite"),
      };
      progress_info!(log, "Optimization loop stopped at iteration {}: {cause}", i + 1);
    },
    None if max_iter == 0 => progress_info!(log, "Optimization loop skipped: the iteration limit is 0"),
    None => progress_info!(log, "Optimization loop reached the iteration limit of {max_iter}"),
  }
}

fn evaluate(
  graph: &Graph,
  partitions: PartitionSet,
  state: &mut LoopState<'_>,
) -> Result<(PartitionSet, Option<ConvergenceReason>), Report> {
  let iteration = compute_iteration(graph, partitions, state)?;
  let lh = iteration.likelihood.log_lh;
  let index = state.trace.len();
  state.trace.push(iteration.likelihood);
  log_iteration_likelihood(index + 1, &iteration.likelihood);
  let stop = state
    .history
    .record(index, lh, &state.branch_lengths, &iteration.partitions, &state.indels);
  Ok((iteration.partitions, stop))
}

fn optimize_iteration(
  graph: &mut Graph,
  mut partitions: PartitionSet,
  iteration: usize,
  settings: &OptimizeLoopSettings,
  topology_ops: TopologyOps,
  state: &mut LoopState<'_>,
  log: &dyn LogSink,
) -> Result<(PartitionSet, bool), Report> {
  let old_branch_lengths = state.branch_lengths.clone();
  let indels = state.indels.recount(graph, &partitions)?;
  let groups = series_groups(graph, &partitions)?;
  let unconverged = if let [_] = groups.as_slice() {
    optimize_edge_lengths(
      graph,
      partitions.total_length(),
      &partitions,
      &indels,
      settings.opt_method,
      &mut state.branch_lengths,
      state.cancel,
    )?
  } else {
    let mut unconverged = UnconvergedEdges::default();
    let all: BTreeSet<GraphEdgeKey> = graph.get_edges().map(|edge| edge.key()).collect();
    for (index, group) in groups.iter().enumerate() {
      if index > 0 {
        (partitions, _) =
          partitions.marginal_update(graph, &branch_lengths_or_zero(&state.branch_lengths), state.cancel)?;
      }
      let view = EdgeGroup {
        partitions: &partitions,
        frozen: all.difference(group).copied().collect(),
      };
      unconverged.extend(optimize_edge_lengths(
        graph,
        partitions.total_length(),
        &view,
        &indels,
        settings.opt_method,
        &mut state.branch_lengths,
        state.cancel,
      )?);
    }
    unconverged
  };
  state.convergence.record(&unconverged, graph, &state.names);
  let zero_optimal_edges = if topology_ops.collapse_short_branches {
    find_zero_optimal_internal_edges(graph, &indels, &state.branch_lengths)
  } else {
    vec![]
  };
  apply_damping(
    &mut state.branch_lengths,
    &old_branch_lengths,
    settings.damping,
    iteration,
  );

  let cleanup = prune_and_merge_in_loop(
    graph,
    partitions,
    &zero_optimal_edges,
    topology_ops,
    &mut state.branch_lengths,
    &mut state.names,
    &mut state.ledger,
  )?;
  if cleanup.topology_changed {
    state.history.topology_changed_after_fit();
  }
  let partitions = update_partition_rates(
    graph,
    cleanup.partitions,
    settings.partition_rates,
    &mut state.branch_lengths,
    Some(&mut state.indels),
    state.cancel,
    log,
  )?;
  Ok((partitions, cleanup.topology_changed))
}

fn log_iteration_likelihood(iteration_number: usize, likelihood: &OptimizeTraceRow) {
  debug!(
    "Iteration {iteration_number}: likelihood {} (sequences: {}, indel: {}, rate: {})",
    float_to_significant_digits(likelihood.log_lh.value(), 7),
    float_to_significant_digits(likelihood.log_lh_seq.value(), 7),
    float_to_significant_digits(likelihood.log_lh_indel.value(), 7),
    float_to_significant_digits(likelihood.indel_rate, 7)
  );
}

fn compute_iteration(
  graph: &Graph,
  partitions: PartitionSet,
  state: &LoopState<'_>,
) -> Result<OptimizeIteration, Report> {
  let branch_lengths = &state.branch_lengths;
  let indels = &state.indels;
  let (partitions, log_lh_seq) =
    partitions.marginal_update(graph, &branch_lengths_or_zero(branch_lengths), state.cancel)?;
  let log_lh_indel = indels
    .recount(graph, &partitions)?
    .total_log_lh(graph, branch_lengths)?;

  Ok(OptimizeIteration {
    partitions,
    likelihood: OptimizeTraceRow {
      log_lh: log_lh_seq + log_lh_indel,
      log_lh_seq,
      log_lh_indel,
      indel_rate: indels.rate(),
      objective: match indels {
        EdgeIndels::Excluded => OptimizeObjective::Sequence,
        EdgeIndels::Included { .. } => OptimizeObjective::SequenceAndIndels,
      },
    },
  })
}

struct LoopState<'a> {
  cancel: &'a dyn Cancel,
  branch_lengths: EdgeMap<Option<f64>>,
  names: NodeNames,
  convergence: ConvergenceSummary,
  indels: EdgeIndels,
  ledger: MergeLedger,
  trace: Vec<OptimizeTraceRow>,
  history: TopologyHistory,
}

impl LoopState<'_> {
  fn restore_best(&mut self, graph: &Graph, partitions: PartitionSet, dp: f64) -> Result<PartitionSet, Report> {
    match mem::replace(&mut self.history, TopologyHistory::new(dp)).into_best() {
      Some(best) if best.iteration() + 1 != self.trace.len() => best
        .restore(
          graph,
          partitions,
          &mut self.branch_lengths,
          &mut self.indels,
          self.cancel,
        )
        .map(|(partitions, _)| partitions),
      _ => Ok(partitions),
    }
  }
}

struct OptimizeIteration {
  partitions: PartitionSet,
  likelihood: OptimizeTraceRow,
}

pub(crate) fn find_zero_optimal_internal_edges(
  graph: &Graph,
  indels: &EdgeIndels,
  branch_lengths: &EdgeMap<Option<f64>>,
) -> Vec<GraphEdgeKey> {
  graph
    .get_edges()
    .filter_map(|edge| {
      let edge_key = edge.key();
      let bl = branch_lengths[&edge_key].unwrap_or(f64::NAN);
      let is_zero_optimal = bl == 0.0 && !graph.is_leaf(edge.target());
      (is_zero_optimal && !indels.term(edge_key).requires_positive_length()).then_some(edge_key)
    })
    .collect_vec()
}

pub(crate) fn prune_and_merge_in_loop(
  graph: &mut Graph,
  mut partitions: PartitionSet,
  zero_optimal_edges: &[GraphEdgeKey],
  topology_ops: TopologyOps,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  names: &mut NodeNames,
  ledger: &mut MergeLedger,
) -> Result<TopologyCleanup, Report> {
  let sparse = partitions.sparse_mut();

  let mut topology_changed = false;

  if !zero_optimal_edges.is_empty() {
    for &edge_key in zero_optimal_edges {
      if branch_lengths.contains_key(edge_key) {
        branch_lengths.insert(edge_key, Some(0.0));
      }
    }

    let groups = sparse_alignment_groups(sparse)?;
    let mut collapsed = 0_usize;
    for &edge_key in zero_optimal_edges {
      if graph.get_edge(edge_key).is_none() {
        continue;
      }
      ledger.reject_collapsed_helper(graph, names, edge_key)?;
      collapse_edge(graph, sparse, &groups, edge_key, branch_lengths)?;
      collapsed += 1;
    }

    if collapsed > 0 {
      debug!("Collapsed {collapsed} zero-optimal internal edges");
      topology_changed = true;
    }
  }

  if resolve_polytomies(graph, names, sparse, topology_ops, branch_lengths, ledger)? > 0 {
    topology_changed = true;
  }

  if !topology_changed {
    return Ok(TopologyCleanup {
      partitions,
      topology_changed,
    });
  }

  graph.build()?;

  Ok(TopologyCleanup {
    partitions: partitions.reconcile_node_states(graph),
    topology_changed,
  })
}

pub(crate) struct TopologyCleanup {
  pub partitions: PartitionSet,
  pub topology_changed: bool,
}

pub(crate) fn apply_initial_guess_mode(
  graph: &Graph,
  indels: &EdgeIndels,
  evidence: &InitialGuessEvidence,
  mode: InitialGuessMode,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  names: &NodeNames,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let invalid_branch_lengths = invalid_branch_length_descriptions(graph, branch_lengths, names)?;
  if let Some(message) = invalid_branch_length_warning(&invalid_branch_lengths) {
    progress_warn!(log, "{message}");
  }

  match mode {
    InitialGuessMode::Auto => {
      guess_initial_branch_lengths(graph, indels, evidence, ExistingBranchLengths::Keep, branch_lengths)
    },
    InitialGuessMode::Always => guess_initial_branch_lengths(
      graph,
      indels,
      evidence,
      ExistingBranchLengths::Overwrite,
      branch_lengths,
    ),
    InitialGuessMode::Never => {
      if !invalid_branch_lengths.is_empty() {
        return make_error!(
          "--initial-branch-lengths=never requires every edge to have a finite, non-negative branch length. \
           Invalid edges:\n  {}\n\
           Use 'auto' to fill in missing values or 'always' to recompute all branch lengths",
          invalid_branch_lengths.join("\n  ")
        );
      }
      if indels.has_indel_edge_with_zero_length(graph, branch_lengths) {
        return make_error!(
          "--initial-branch-lengths=never requires non-zero branch lengths on edges that carry indels, \
           but some indel-bearing edges have branch length zero. \
           The Poisson indel log-likelihood diverges at t=0 when k>0, so zero is not a valid input there. \
           Use 'auto' or 'always' to bootstrap these edges, or provide positive branch lengths"
        );
      }
      Ok(())
    },
  }
}

pub(super) fn invalid_branch_length_warning(invalid_branch_lengths: &[String]) -> Option<String> {
  (!invalid_branch_lengths.is_empty()).then(|| {
    format!(
      "Input tree contains invalid branch lengths (expected finite values >= 0):\n  {}\n\
       Use --initial-branch-lengths=auto to replace invalid values or \
       --initial-branch-lengths=always to recompute all branch lengths",
      invalid_branch_lengths.join("\n  ")
    )
  })
}
