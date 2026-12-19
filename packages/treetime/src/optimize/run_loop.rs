use crate::branch_lengths::branch_lengths_or_zero;
use crate::branch_lengths::invalid_branch_length_descriptions;
use crate::cancel::Cancel;
use crate::optimize::dispatch::{guess_initial_branch_lengths, move_timeless_lengths, optimize_edge_lengths};
use crate::optimize::gather::{EdgeGroup, InitialGuessEvidence, series_groups};
use crate::optimize::indel::{EdgeIndels, IndelPolicy};
use crate::optimize::iteration::apply_damping;
use crate::optimize::loop_history::{ConvergenceReason, TopologyHistory};
use crate::optimize::params::ExistingBranchLengths;
use crate::optimize::params::{InitialGuessMode, OptimizeLoopSettings, TopologyOps};
use crate::optimize::partition_rates::update_partition_rates;
use crate::optimize::solver_outcome::{ConvergenceSummary, UnconvergedEdges};
use crate::optimize::topology::collapse::{collapse_edge, collapse_short_internal_edges};
use crate::optimize::topology::merge_shared_mutations::MergeLedger;
use crate::optimize::topology::regraft::{RegraftMemory, regraft_round_in_partitions};
use crate::optimize::topology::resolve_polytomy::resolve_polytomies;
use crate::optimize::trace::{OptimizeObjective, OptimizePhase, OptimizeTraceRow};
use crate::partition::marginal::sparse::alignment_indels::sparse_alignment_groups;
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
use treetime_graph::node_names::NodeNames;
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
  let regrafting = topology_ops.regraft.is_some();
  let mut state = LoopState {
    cancel,
    indels,
    phase: if regrafting {
      OptimizePhase::Regraft
    } else {
      OptimizePhase::Final
    },
    branch_lengths,
    names,
    convergence: ConvergenceSummary::default(),
    ledger: MergeLedger::new(if regrafting { IndelPolicy::Exclude } else { indel_policy }),
    trace: Vec::with_capacity(max_iter + 2),
    history: TopologyHistory::new(dp),
    regraft_memory: RegraftMemory::default(),
  };

  let partitions = if regrafting {
    regraft_phase(graph, partitions, settings, &mut state, log)?
  } else {
    partitions
  };
  let topology_ops = match topology_ops.regraft {
    Some(_) => TopologyOps {
      merge_siblings: false,
      flip_parent_child: false,
      regraft: None,
      ..topology_ops
    },
    None => topology_ops,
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

fn regraft_phase(
  graph: &mut Graph,
  partitions: PartitionSet,
  settings: &OptimizeLoopSettings,
  state: &mut LoopState<'_>,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let OptimizeLoopSettings {
    max_iter,
    dp,
    indel_policy,
    topology_ops,
    ..
  } = *settings;
  let (mut partitions, stopped_at, _) = iterate(graph, partitions, settings, topology_ops, state, log)?;
  if stopped_at.is_none() && max_iter > 0 {
    (partitions, _) = evaluate(graph, partitions, state)?;
  }
  log_stop(log, stopped_at, max_iter, dp);
  let partitions = state.restore_best(graph, partitions, dp)?;
  match state.indels {
    EdgeIndels::Included { .. } => progress_info!(
      log,
      "Regraft rounds done; optimizing branch lengths with the indel term on the regrafted topology"
    ),
    EdgeIndels::Excluded => progress_info!(
      log,
      "Regraft rounds done; optimizing branch lengths on the regrafted topology"
    ),
  }
  let evidence = InitialGuessEvidence::gather(graph, &partitions)?;
  let recounted = state.indels.recount(graph, &partitions)?;
  guess_initial_branch_lengths(
    graph,
    &recounted,
    &evidence,
    ExistingBranchLengths::Keep,
    &mut state.branch_lengths,
  )?;
  state.phase = OptimizePhase::Final;
  state.ledger = MergeLedger::new(indel_policy);
  Ok(partitions)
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
  partitions: PartitionSet,
  iteration: usize,
  settings: &OptimizeLoopSettings,
  topology_ops: TopologyOps,
  state: &mut LoopState<'_>,
  log: &dyn LogSink,
) -> Result<(PartitionSet, bool), Report> {
  let (mut partitions, regrafted) = regraft_in_loop(graph, partitions, topology_ops, state, log)?;
  let old_branch_lengths = state.branch_lengths.clone();
  let indels = state.objective_indels().recount(graph, &partitions)?;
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
  let zero_optimal_edges = if topology_ops.collapse_short_branches && topology_ops.regraft.is_none() {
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

  let links = topology_ops.regraft.map(|_| RegraftMemory::links(graph));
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
    if let Some(links) = &links {
      state.regraft_memory.touch_relinked(links, graph);
    }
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
  Ok((partitions, regrafted || cleanup.topology_changed))
}

fn regraft_in_loop(
  graph: &mut Graph,
  mut partitions: PartitionSet,
  topology_ops: TopologyOps,
  state: &mut LoopState<'_>,
  log: &dyn LogSink,
) -> Result<(PartitionSet, bool), Report> {
  let Some(settings) = topology_ops.regraft else {
    return Ok((partitions, false));
  };
  let round = loop {
    let round = regraft_round_in_partitions(
      graph,
      partitions.sparse_mut(),
      settings,
      &mut state.branch_lengths,
      &mut state.names,
      &mut state.regraft_memory,
      state.cancel,
    )?;
    if round.moves > 0 || round.full {
      break round;
    }
    debug!(
      "Regraft round: no subtree moved near the last moves ({} subtrees walked, {} places scored); walking all",
      round.walked, round.places
    );
  };
  if round.moves == 0 {
    progress_info!(
      log,
      "Regraft round: no subtree moved ({} subtrees walked, {} places scored)",
      round.walked,
      round.places
    );
    return Ok((partitions, false));
  }
  state.history.topology_changed_before_fit();
  let lengths = branch_lengths_or_zero(&state.branch_lengths);
  let log_lh_seq;
  (partitions, log_lh_seq) = partitions
    .reconcile_node_states(graph)
    .marginal_update(graph, &lengths, state.cancel)?;
  let before = state.trace.last().map_or(log_lh_seq, |row| row.log_lh_seq);
  progress_info!(
    log,
    "Regraft round: {} subtrees moved, sequence log-likelihood gain {} (predicted {}, {} subtrees walked, {} places scored)",
    round.moves,
    float_to_significant_digits(log_lh_seq.value() - before.value(), 4),
    float_to_significant_digits(round.gain, 4),
    round.walked,
    round.places
  );
  Ok((partitions, true))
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
  let indels = state.objective_indels();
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
      phase: state.phase,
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
  phase: OptimizePhase,
  ledger: MergeLedger,
  trace: Vec<OptimizeTraceRow>,
  history: TopologyHistory,
  regraft_memory: RegraftMemory,
}

impl LoopState<'_> {
  fn objective_indels(&self) -> &EdgeIndels {
    match self.phase {
      OptimizePhase::Regraft => &EdgeIndels::Excluded,
      OptimizePhase::Final => &self.indels,
    }
  }

  fn restore_best(&mut self, graph: &Graph, partitions: PartitionSet, dp: f64) -> Result<PartitionSet, Report> {
    match mem::replace(&mut self.history, TopologyHistory::new(dp)).into_best() {
      Some(best) if best.iteration() + 1 != self.trace.len() => best.restore(
        graph,
        partitions,
        &mut self.branch_lengths,
        &mut self.indels,
        self.cancel,
      ),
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
