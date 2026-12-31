//! Rounds of SPR moves: the candidates of every subtree, a greedy choice of compatible moves, and a batch accepted
//! against the best single move, halved until it is, or rolled back. See `kb/proposals/spr-move-selection.md`.

use crate::cancel::Cancel;
#[cfg(test)]
use crate::cancel::NoopCancel;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::placement::{
  FitSettings, PartitionMessages, Placements, SearchCache, SiblingEquivalence, validate_placement_partitions,
};
use crate::partition::marginal::sparse::regraft::{Move, MoveBatch};
use eyre::Report;
use itertools::{Itertools, izip};
use log::debug;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::time::{Duration, Instant};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_utils::make_internal_report;

/// What a round searches and what it accepts.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RoundSettings {
  /// How many edges from the pruned subtree the walk scores places.
  pub(crate) radius: usize,
  /// The parsimony slack of the places the walk scores.
  pub(crate) slack: usize,
  /// How many places of each subtree are fitted and offered.
  pub(crate) shortlist: usize,
  /// The least gain over the tree a candidate needs.
  pub(crate) min_gain: f64,
  /// How many edges each footprint is widened by.
  pub(crate) margin: usize,
  /// How far a batch may fall short of the best single gain and still be accepted, for the error of folding.
  pub(crate) tolerance: f64,
  /// How the shortlisted places are fitted; `fit_above` is set per round from `fit_margin`.
  pub(crate) fit: FitSettings,
  /// How far below the least gain a place may score at its starting lengths and still be fitted.
  pub(crate) fit_margin: f64,
}

impl RoundSettings {
  /// A search that fits loosely and attaches at nodes by the pendant.
  pub(crate) fn search(radius: usize, slack: usize, min_gain: f64) -> Self {
    Self {
      radius,
      slack,
      shortlist: 3,
      min_gain,
      margin: 0,
      tolerance: 1e-3,
      fit: FitSettings {
        rounds: 4,
        tolerance: 1e-4,
        ridge_tolerance: 1e-3,
        zero_arms: true,
        fit_above: f64::NEG_INFINITY,
      },
      // Fitting can lift a place by tens of log units above its score at the parsimony split, so no place is skipped
      // by default.
      fit_margin: f64::INFINITY,
    }
  }
}

/// A move with its gain over the tree, from one pass: its fitted log-likelihood minus that of the tree.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Candidate {
  pub(crate) mv: Move,
  pub(crate) gain: f64,
}

/// The shortlisted places of every subtree whose gain over the tree, `log_lh`, exceeds the least gain, best first,
/// ties in the order of their edges.
#[cfg(test)]
pub(crate) fn candidates(
  graph: &Graph,
  lengths: &EdgeMap<f64>,
  parts: &[PartitionMessages<'_>],
  log_lh: f64,
  settings: &RoundSettings,
  cancel: &dyn Cancel,
  progress: &mut dyn FnMut(&SearchProgress),
) -> Result<Vec<Candidate>, Report> {
  validate_placement_partitions(parts)?;
  let caches: Vec<SearchCache> = parts.iter().map(|_| SearchCache::new()).collect();
  let siblings = SiblingEquivalence::new(graph, lengths, parts);
  let edges: Vec<GraphEdgeKey> = graph.get_edges().map(|edge| edge.key()).collect();
  candidates_for_edges(
    graph,
    lengths,
    parts,
    &caches,
    &siblings,
    &edges,
    log_lh,
    settings,
    cancel,
    progress,
  )
}

#[expect(clippy::too_many_arguments, reason = "shared search inputs and round-level caches")]
fn candidates_for_edges(
  graph: &Graph,
  lengths: &EdgeMap<f64>,
  parts: &[PartitionMessages<'_>],
  caches: &[SearchCache],
  siblings: &SiblingEquivalence<'_>,
  edges: &[GraphEdgeKey],
  log_lh: f64,
  settings: &RoundSettings,
  cancel: &dyn Cancel,
  progress: &mut dyn FnMut(&SearchProgress),
) -> Result<Vec<Candidate>, Report> {
  let mut found = vec![];
  let total = edges.len();
  for (done, &pruned) in edges.iter().enumerate() {
    cancel.check()?;
    progress(&SearchProgress {
      done,
      total,
      candidates: found.len(),
      pruned,
    });
    if siblings.skip_pruned(pruned)? || !MoveBatch::prunable(graph, pruned)? {
      continue;
    }
    let placements = Placements::with_cache(graph, lengths, pruned, parts, Some(caches), Some(siblings))?;
    let fit = FitSettings {
      fit_above: log_lh + settings.min_gain - settings.fit_margin,
      ..settings.fit
    };
    for place in placements.fitted_with(settings.radius, settings.slack, settings.shortlist, &fit)? {
      let gain = place.log_lh.value() - log_lh;
      if gain > settings.min_gain {
        found.push(Candidate {
          mv: Move {
            pruned,
            target: place.target,
            lengths: place.lengths,
          },
          gain,
        });
      }
    }
  }
  found.sort_by(|a, b| {
    b.gain
      .total_cmp(&a.gain)
      .then_with(|| (a.mv.pruned, a.mv.target).cmp(&(b.mv.pruned, b.mv.target)))
  });
  Ok(found)
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct SearchProgress {
  pub(crate) done: usize,
  pub(crate) total: usize,
  pub(crate) candidates: usize,
  pub(crate) pruned: GraphEdgeKey,
}

pub(crate) struct Throttle {
  every: Duration,
  last: Instant,
}

impl Throttle {
  pub(crate) fn new(every: Duration, start: Instant) -> Self {
    Self { every, last: start }
  }

  pub(crate) fn due(&mut self, now: Instant) -> bool {
    if now.saturating_duration_since(self.last) < self.every {
      return false;
    }
    self.last = now;
    true
  }
}

const SEARCH_PROGRESS_EVERY: Duration = Duration::from_secs(10);

/// Graph distance (in edges from the touched nodes of the previous accepted batch) searched first on
/// rounds after the first within an SPR cycle before falling back to the rest of the tree.
///
/// Must stay `>= 1`: every leaf sibling equivalence class shares its parent node, so a radius of at
/// least 1 guarantees that whenever any leaf of a class falls inside `local_set`, its parent is
/// also within distance `<= LOCAL_PRUNE_RADIUS` and therefore its primary representative edge is
/// included in `local_set` too.
const LOCAL_PRUNE_RADIUS: usize = 2;
const _: () = assert!(LOCAL_PRUNE_RADIUS >= 1);

/// The nodes whose neighbourhood a move changes, in the tree before the round, and the root of the moved subtree.
#[derive(Clone, Debug)]
pub(crate) struct Footprint {
  /// The path from the parent of the subtree to the upper end of the target, the root of the subtree, the lower end of
  /// the target, and the grandparent and the sibling where the parent has one other child.
  pub(crate) core: BTreeSet<GraphNodeKey>,
  /// The ends of the pruned edge and of the target edge, the grandparent and the sibling.
  pub(crate) endpoints: BTreeSet<GraphNodeKey>,
  /// The core and every node within the margin of it.
  pub(crate) widened: BTreeSet<GraphNodeKey>,
  pub(crate) root: GraphNodeKey,
}

impl Footprint {
  pub(crate) fn new(graph: &Graph, mv: Move, margin: usize) -> Result<Self, Report> {
    let (parent, subtree) = graph.edge_endpoints(mv.pruned)?;
    let (upper, lower) = graph.edge_endpoints(mv.target)?;
    let mut endpoints = BTreeSet::from([parent, subtree, upper, lower]);
    let others = neighbours(graph, parent)?
      .into_iter()
      .filter(|&node| node != subtree)
      .collect_vec();
    // Below a polytomy the parent stays and its other children keep their edges; otherwise both other neighbours, the
    // grandparent and the sibling, or the two children of a root, join or change.
    if others.len() <= 2 {
      endpoints.extend(others);
    }
    let mut core = endpoints.clone();
    core.extend(path_nodes(graph, parent, upper)?);
    let mut widened = core.clone();
    let mut frontier = core.iter().copied().collect_vec();
    for _ in 0..margin {
      let mut next = vec![];
      for node in frontier {
        for neighbour in neighbours(graph, node)? {
          if widened.insert(neighbour) {
            next.push(neighbour);
          }
        }
      }
      frontier = next;
    }
    Ok(Self {
      core,
      endpoints,
      widened,
      root: subtree,
    })
  }
}

/// Why the selector left out a candidate.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Rejection {
  /// Its subtree moves already.
  SubtreeMoved,
  /// It shares an end of a pruned or target edge, a grandparent or a sibling with a chosen move.
  Endpoint,
  /// It shares only nodes inside the paths of a chosen move.
  Interior,
  /// It lies in the subtree of a chosen move, or a chosen move lies in its subtree.
  Nested,
  /// Only the widened footprints meet.
  Margin,
}

/// The moves a round applies, best first, and the candidates it left out by cause: how many and their summed gain.
#[derive(Clone, Debug, Default)]
pub(crate) struct Selection {
  pub(crate) chosen: Vec<Candidate>,
  pub(crate) rejected: BTreeMap<Rejection, (usize, f64)>,
}

/// The candidates, best first, taken greedily where they are compatible with every move taken before: their
/// footprints are disjoint and neither lies in the other's subtree. A footprint is connected and holds the root of its
/// subtree, so one disjoint from a chosen footprint lies in the chosen subtree exactly when its root does, and holds a
/// chosen footprint in its subtree exactly when a chosen root lies below its own.
pub(crate) fn select(graph: &Graph, candidates: &[Candidate], margin: usize) -> Result<Selection, Report> {
  let mut selection = Selection::default();
  let mut moved = BTreeSet::new();
  let mut core_owner: BTreeMap<GraphNodeKey, usize> = BTreeMap::new();
  let mut widened_taken = BTreeSet::new();
  let mut endpoints_taken = BTreeSet::new();
  let mut chosen_roots = BTreeSet::new();
  let mut above_chosen_roots = BTreeSet::new();
  for &candidate in candidates {
    let footprint = Footprint::new(graph, candidate.mv, margin)?;
    let rejection = if moved.contains(&candidate.mv.pruned) {
      Some(Rejection::SubtreeMoved)
    } else if footprint.core.iter().any(|node| core_owner.contains_key(node)) {
      let shared_endpoint = footprint
        .core
        .iter()
        .filter(|node| core_owner.contains_key(node))
        .any(|node| footprint.endpoints.contains(node) || endpoints_taken.contains(node));
      Some(if shared_endpoint {
        Rejection::Endpoint
      } else {
        Rejection::Interior
      })
    } else if above_chosen_roots.contains(&footprint.root)
      || ancestors(graph, footprint.root)?.any(|node| chosen_roots.contains(&node))
    {
      Some(Rejection::Nested)
    } else if footprint.widened.iter().any(|node| widened_taken.contains(node)) {
      Some(Rejection::Margin)
    } else {
      None
    };
    if let Some(rejection) = rejection {
      let entry = selection.rejected.entry(rejection).or_insert((0, 0.0));
      entry.0 += 1;
      entry.1 += candidate.gain;
      continue;
    }
    let index = selection.chosen.len();
    moved.insert(candidate.mv.pruned);
    core_owner.extend(footprint.core.iter().map(|&node| (node, index)));
    widened_taken.extend(footprint.widened);
    endpoints_taken.extend(footprint.endpoints);
    chosen_roots.insert(footprint.root);
    above_chosen_roots.extend(std::iter::once(footprint.root).chain(ancestors(graph, footprint.root)?));
    selection.chosen.push(candidate);
  }
  Ok(selection)
}

/// One batch a round tried: its number of moves, its predicted and its realised gain.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Attempt {
  pub(crate) moves: usize,
  pub(crate) predicted: f64,
  pub(crate) realised: f64,
}

/// The chosen moves, best first, tried as one batch by `realise`, which returns the gain it realised: accepted when it
/// reaches the gain of the best move less the tolerance, otherwise halved to the better half and tried again, down to
/// the best move alone. Returns the attempts and the number of moves accepted, if any.
pub(crate) fn accept_by_halving(
  chosen: &[Candidate],
  tolerance: f64,
  mut realise: impl FnMut(&[Candidate]) -> Result<f64, Report>,
) -> Result<(Vec<Attempt>, Option<usize>), Report> {
  let Some(best) = chosen.first() else {
    return Ok((vec![], None));
  };
  let mut attempts = vec![];
  let mut count = chosen.len();
  loop {
    let batch = &chosen[..count];
    let realised = realise(batch)?;
    attempts.push(Attempt {
      moves: count,
      predicted: batch.iter().map(|candidate| candidate.gain).sum(),
      realised,
    });
    if realised.is_finite() && realised > 0.0 && realised >= best.gain - tolerance {
      return Ok((attempts, Some(count)));
    }
    if count == 1 {
      return Ok((attempts, None));
    }
    count = count.div_ceil(2);
  }
}

/// The tree, its branch lengths and the partitions with the messages of their last pass, and its log-likelihood.
#[derive(Clone)]
pub(crate) struct Refined {
  pub(crate) graph: Graph,
  pub(crate) lengths: EdgeMap<f64>,
  pub(crate) partitions: Vec<SparseReconstruction>,
  pub(crate) log_lh: f64,
}

/// What one round found, chose and tried.
#[derive(Clone, Debug, Default)]
pub(crate) struct Round {
  pub(crate) candidates: usize,
  pub(crate) selection: Selection,
  pub(crate) attempts: Vec<Attempt>,
  /// The number of moves applied, none when the round left the tree as it was.
  pub(crate) accepted: Option<usize>,
  /// How many edges this round searched, and how many edges the tree had.
  pub(crate) searched_edges: usize,
  pub(crate) total_edges: usize,
  /// The time spent finding and choosing candidates, and applying batches with their passes.
  pub(crate) search_time: Duration,
  pub(crate) apply_time: Duration,
}

impl Refined {
  /// The tree after one pass over the partitions, which gives the messages a round searches and its log-likelihood.
  #[cfg(test)]
  pub(crate) fn new(
    graph: Graph,
    lengths: EdgeMap<f64>,
    partitions: Vec<SparseReconstruction>,
    cancel: &dyn Cancel,
  ) -> Result<Self, Report> {
    let mut passed = vec![];
    let mut log_lh = 0.0;
    for partition in partitions {
      let (partition, part_log_lh) = partition.marginal_update(&graph, &lengths, cancel)?;
      log_lh += part_log_lh.value();
      passed.push(partition);
    }
    Ok(Self {
      graph,
      lengths,
      partitions: passed,
      log_lh,
    })
  }

  /// One round: the candidates of every subtree on the messages of the last pass, the compatible ones chosen, and the
  /// batch applied to copies and accepted by `fn accept_by_halving()`. The tree changes only when a batch is accepted,
  /// so a round never leaves it worse than the best move less the tolerance, and a rejected round leaves it as it was.
  #[cfg_attr(
    not(test),
    expect(dead_code, reason = "production loop calls round_near; tests call round directly")
  )]
  pub(crate) fn round(&mut self, settings: &RoundSettings, cancel: &dyn Cancel) -> Result<Round, Report> {
    let (round, _) = self.round_near(settings, None, cancel)?;
    Ok(round)
  }

  /// Like [`Self::round`], but when `touched` is `Some`, searches prunes within `LOCAL_PRUNE_RADIUS` edges of
  /// `touched` first and falls back to the remaining edges of the tree (reusing the same round caches) if the local
  /// search accepts no moves. Returns the round summary and the nodes touched by the accepted batch.
  pub(crate) fn round_near(
    &mut self,
    settings: &RoundSettings,
    touched: Option<&BTreeSet<GraphNodeKey>>,
    cancel: &dyn Cancel,
  ) -> Result<(Round, BTreeSet<GraphNodeKey>), Report> {
    let round_started = Instant::now();
    let total_edges = self.graph.get_edges().count();
    let local_set = match touched {
      Some(seeds) if !seeds.is_empty() => {
        let near = edges_within_distance(&self.graph, seeds, LOCAL_PRUNE_RADIUS)?;
        (near.len() < total_edges).then_some(near)
      },
      _ => None,
    };

    let mut apply_time = Duration::ZERO;
    let mut searched_edges = 0_usize;

    let (found, final_selection, attempts, accepted, result) = {
      // Build PathStates, lazy SearchCache, and lazy per-parent SiblingEquivalence once so a
      // local-to-full fallback reuses all cached frames, propagated arms, and polytomy hub products
      // without repeating any edge.
      let schedule = GraphSchedule::new(&self.graph)?;
      let states = self
        .partitions
        .iter()
        .map(|part| PathStates::new(&part.partition, &schedule))
        .collect::<Result<Vec<_>, Report>>()?;
      let parts = izip!(&self.partitions, &states)
        .map(|(part, states)| PartitionMessages {
          partition: &part.partition,
          states,
          gtr: &part.gtr,
          backward: &part.edges.backward,
          forward: &part.edges.forward,
        })
        .collect_vec();
      validate_placement_partitions(&parts)?;
      let caches: Vec<SearchCache> = parts.iter().map(|_| SearchCache::new()).collect();
      let siblings = SiblingEquivalence::new(&self.graph, &self.lengths, &parts);

      let mut run_edges = |edges: &[GraphEdgeKey]| -> Result<Vec<Candidate>, Report> {
        let started = Instant::now();
        let mut throttle = Throttle::new(SEARCH_PROGRESS_EVERY, started);
        let found = crate::partition::marginal::sparse::primitive_profile::run_profiled_same_thread(|| {
          candidates_for_edges(
            &self.graph,
            &self.lengths,
            &parts,
            &caches,
            &siblings,
            edges,
            self.log_lh,
            settings,
            cancel,
            &mut |at| {
              let now = Instant::now();
              if throttle.due(now) {
                debug!(
                  "SPR search: {}/{} prunes, {} candidates, {:.1?}, at edge {}",
                  at.done,
                  at.total,
                  at.candidates,
                  now - started,
                  at.pruned
                );
              }
            },
          )
        })?;
        searched_edges += edges.len();
        Ok(found)
      };

      let mut try_apply = |chosen: &[Candidate]| -> Result<(Vec<Attempt>, Option<usize>, Option<Self>), Report> {
        let started_apply = Instant::now();
        let mut applied_tree = None;
        let (attempts, accepted) = accept_by_halving(chosen, settings.tolerance, |batch| {
          applied_tree = None;
          let applied = self.applied(batch, cancel)?;
          let realised = applied.log_lh - self.log_lh;
          applied_tree = Some(applied);
          Ok(realised)
        })?;
        apply_time += started_apply.elapsed();
        Ok((attempts, accepted, applied_tree))
      };

      let first_edges: Vec<GraphEdgeKey> = match &local_set {
        Some(local) => local.iter().copied().collect(),
        None => self.graph.get_edges().map(|edge| edge.key()).collect(),
      };

      let mut found = run_edges(&first_edges)?;
      let selection = select(&self.graph, &found, settings.margin)?;
      let (mut attempts, mut accepted, mut result) = try_apply(&selection.chosen)?;
      let mut final_selection = selection;

      if accepted.is_none()
        && let Some(local) = &local_set
      {
        // Defer collecting the remaining edges until fallback is actually needed, preserving graph edge order.
        let rest: Vec<GraphEdgeKey> = self
          .graph
          .get_edges()
          .map(|edge| edge.key())
          .filter(|key| !local.contains(key))
          .collect();
        if !rest.is_empty() {
          let rest_found = run_edges(&rest)?;
          if !rest_found.is_empty() {
            found.extend(rest_found);
            found.sort_by(|a, b| {
              b.gain
                .total_cmp(&a.gain)
                .then_with(|| (a.mv.pruned, a.mv.target).cmp(&(b.mv.pruned, b.mv.target)))
            });
            let selection = select(&self.graph, &found, settings.margin)?;
            let same_batch = selection.chosen.len() == final_selection.chosen.len()
              && izip!(&selection.chosen, &final_selection.chosen)
                .all(|(a, b)| (a.mv.pruned, a.mv.target) == (b.mv.pruned, b.mv.target));
            if !same_batch {
              let (rest_attempts, rest_accepted, rest_result) = try_apply(&selection.chosen)?;
              attempts.extend(rest_attempts);
              accepted = rest_accepted;
              result = rest_result;
              final_selection = selection;
            }
          }
        }
      }

      (found, final_selection, attempts, accepted, result)
    };

    let search_time = round_started.elapsed().saturating_sub(apply_time);

    let touched_after = if let Some(count) = accepted
      && let Some(applied) = result
    {
      let next_touched = touched_after_batch(&self.graph, &applied.graph, &final_selection.chosen[..count])?;
      *self = applied;
      next_touched
    } else {
      BTreeSet::new()
    };

    Ok((
      Round {
        candidates: found.len(),
        selection: final_selection,
        attempts,
        accepted,
        searched_edges,
        total_edges,
        search_time,
        apply_time,
      },
      touched_after,
    ))
  }

  /// The candidates of every subtree on the messages of the last pass, best first (`fn candidates()`).
  #[cfg(test)]
  pub(crate) fn candidates(&self, settings: &RoundSettings) -> Result<Vec<Candidate>, Report> {
    self.search(settings, &NoopCancel, &mut |_| {})
  }

  #[cfg(test)]
  pub(crate) fn search(
    &self,
    settings: &RoundSettings,
    cancel: &dyn Cancel,
    progress: &mut dyn FnMut(&SearchProgress),
  ) -> Result<Vec<Candidate>, Report> {
    self.with_messages(|parts| {
      candidates(
        &self.graph,
        &self.lengths,
        parts,
        self.log_lh,
        settings,
        cancel,
        progress,
      )
    })
  }

  /// What fitting the stay of each subtree gains over the tree, a diagnostic of how far the branch lengths are from
  /// their optimum around it.
  #[cfg(test)]
  pub(crate) fn fitted_stay_gains(&self, pruned: &[GraphEdgeKey]) -> Result<Vec<f64>, Report> {
    self.with_messages(|parts| {
      pruned
        .iter()
        .map(|&edge| {
          let placements = Placements::new(&self.graph, &self.lengths, edge, parts)?;
          Ok(placements.fitted_stay()?.log_lh.value() - self.log_lh)
        })
        .collect()
    })
  }

  /// Runs `run` on the messages of the last pass, with the path states it needs.
  #[cfg(test)]
  pub(crate) fn with_messages<T>(
    &self,
    run: impl FnOnce(&[PartitionMessages<'_>]) -> Result<T, Report>,
  ) -> Result<T, Report> {
    let schedule = GraphSchedule::new(&self.graph)?;
    let states = self
      .partitions
      .iter()
      .map(|part| PathStates::new(&part.partition, &schedule))
      .collect::<Result<Vec<_>, Report>>()?;
    let parts = izip!(&self.partitions, &states)
      .map(|(part, states)| PartitionMessages {
        partition: &part.partition,
        states,
        gtr: &part.gtr,
        backward: &part.edges.backward,
        forward: &part.edges.forward,
      })
      .collect_vec();
    run(&parts)
  }

  /// The tree with the moves applied one after another, and one pass over the partitions. Every move must apply: the
  /// selector chose them compatible.
  pub(crate) fn applied(&self, batch: &[Candidate], cancel: &dyn Cancel) -> Result<Self, Report> {
    let mut graph = self.graph.clone();
    let mut lengths = self.lengths.clone();
    let seeds = self
      .partitions
      .iter()
      .map(|part| {
        SparseReconstruction::seeded(part.partition.clone(), part.gtr.clone(), part.node_states.clone())
          .keeping_layout(part.layout.clone())
      })
      .collect();
    let mut moves = MoveBatch::new(seeds)?;
    for (number, candidate) in batch.iter().enumerate() {
      cancel.check()?;
      if !MoveBatch::applies(&graph, candidate.mv)? {
        return Err(make_internal_report!(
          "Move {number} of a batch of {}, of the subtree below edge {} onto edge {}, does not apply after the moves \
           before it",
          batch.len(),
          candidate.mv.pruned,
          candidate.mv.target
        ));
      }
      moves.apply(&mut graph, &mut lengths, candidate.mv)?;
    }
    let finished = moves.finish(&mut graph)?;
    let mut partitions = vec![];
    let mut log_lh = 0.0;
    for partition in finished {
      let (partition, part_log_lh) = partition.marginal_update(&graph, &lengths, cancel)?;
      log_lh += part_log_lh.value();
      partitions.push(partition);
    }
    Ok(Self {
      graph,
      lengths,
      partitions,
      log_lh,
    })
  }
}

/// All edges of `graph` with at least one endpoint within `max_dist` edges of `seeds`.
fn edges_within_distance(
  graph: &Graph,
  seeds: &BTreeSet<GraphNodeKey>,
  max_dist: usize,
) -> Result<BTreeSet<GraphEdgeKey>, Report> {
  let mut dist: BTreeMap<GraphNodeKey, usize> = BTreeMap::new();
  let mut queue: VecDeque<GraphNodeKey> = VecDeque::new();
  for &seed in seeds {
    if graph.get_node(seed).is_some() && dist.insert(seed, 0).is_none() {
      queue.push_back(seed);
    }
  }
  while let Some(node) = queue.pop_front() {
    let d = dist[&node];
    if d >= max_dist {
      continue;
    }
    for neighbour in neighbours(graph, node)? {
      if let std::collections::btree_map::Entry::Vacant(slot) = dist.entry(neighbour) {
        slot.insert(d + 1);
        queue.push_back(neighbour);
      }
    }
  }
  let mut edges = BTreeSet::new();
  for &node_key in dist.keys() {
    if let Some(node) = graph.get_node(node_key) {
      edges.extend(node.inbound().iter().copied());
      edges.extend(node.outbound().iter().copied());
    }
  }
  Ok(edges)
}

/// Surviving nodes of the accepted moves' core footprints plus the new attachment vertices in `after`.
fn touched_after_batch(
  before: &Graph,
  after: &Graph,
  batch: &[Candidate],
) -> Result<BTreeSet<GraphNodeKey>, Report> {
  let mut touched = BTreeSet::new();
  for candidate in batch {
    let footprint = Footprint::new(before, candidate.mv, 0)?;
    for node in footprint.core {
      if after.get_node(node).is_some() {
        touched.insert(node);
      }
    }
    for edge in [candidate.mv.pruned, candidate.mv.target] {
      if let Ok((parent, child)) = after.edge_endpoints(edge) {
        touched.insert(parent);
        touched.insert(child);
      }
    }
  }
  Ok(touched)
}

/// The nodes next to `node`: its parent and its children.
fn neighbours(graph: &Graph, node: GraphNodeKey) -> Result<Vec<GraphNodeKey>, Report> {
  let mut found = graph
    .node_parent(node)?
    .map(|(parent, _)| parent)
    .into_iter()
    .collect_vec();
  if let Some(node) = graph.get_node(node) {
    found.extend(graph.children_of(node).map(|(child, _)| child.key()));
  }
  Ok(found)
}

/// The ancestors of `node`, nearest first, without `node`.
fn ancestors(graph: &Graph, node: GraphNodeKey) -> Result<impl Iterator<Item = GraphNodeKey>, Report> {
  let mut found = vec![];
  let mut at = node;
  while let Some((parent, _)) = graph.node_parent(at)? {
    found.push(parent);
    at = parent;
  }
  Ok(found.into_iter())
}

/// The nodes of the path between two nodes, both included.
fn path_nodes(graph: &Graph, from: GraphNodeKey, to: GraphNodeKey) -> Result<Vec<GraphNodeKey>, Report> {
  let up = std::iter::once(from).chain(ancestors(graph, from)?).collect_vec();
  let down = std::iter::once(to).chain(ancestors(graph, to)?).collect_vec();
  let shared = izip!(up.iter().rev(), down.iter().rev())
    .take_while(|(a, b)| a == b)
    .count();
  if shared == 0 {
    return Err(make_internal_report!("Nodes {from} and {to} share no ancestor"));
  }
  Ok(
    up[..=up.len() - shared]
      .iter()
      .chain(down[..down.len() - shared].iter().rev())
      .copied()
      .collect(),
  )
}

#[cfg(test)]
mod tests {
  use super::{Candidate, Footprint, Rejection, accept_by_halving, select};
  use crate::partition::marginal::sparse::placement::Lengths;
  use crate::partition::marginal::sparse::regraft::Move;
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use std::collections::BTreeSet;
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::graph::Graph;
  use treetime_graph::node_names::NodeNames;
  use treetime_io::nwk::{NwkParse, nwk_read};

  /// A tree with a polytomy at `w`, deep clades on both sides of the root, and room for moves that share only an
  /// interior node of their paths.
  const NEWICK: &[u8] = b"(((((A,B)x,(N,O)q)p,C)y,(D,E)z,(((K,L)s,M)t)t2)w,(F,(G,H)u)v)r;";

  struct Tree {
    graph: Graph,
    names: NodeNames,
  }

  impl Tree {
    fn new() -> Result<Self, Report> {
      let NwkParse { graph, names, .. } = nwk_read(NEWICK)?;
      Ok(Self { graph, names })
    }

    /// The edge into the named node.
    fn edge(&self, name: &str) -> GraphEdgeKey {
      self
        .graph
        .get_edges()
        .map(|edge| edge.key())
        .find(|&edge| {
          self
            .graph
            .edge_endpoints(edge)
            .is_ok_and(|(_, child)| &self.names[child] == name)
        })
        .unwrap()
    }

    fn candidate(&self, pruned: &str, target: &str, gain: f64) -> Candidate {
      Candidate {
        mv: Move {
          pruned: self.edge(pruned),
          target: self.edge(target),
          lengths: Lengths {
            above: 0.1,
            below: 0.1,
            pendant: 0.1,
          },
        },
        gain,
      }
    }

    fn names(&self, nodes: &BTreeSet<treetime_graph::node::GraphNodeKey>) -> Vec<String> {
      nodes.iter().map(|&node| self.names[node].to_owned()).sorted().collect()
    }

    /// The chosen moves as `pruned -> target` and the rejections by cause.
    fn selected(
      &self,
      candidates: &[Candidate],
      margin: usize,
    ) -> Result<(Vec<String>, Vec<(Rejection, usize)>), Report> {
      let selection = select(&self.graph, candidates, margin)?;
      let name = |edge| -> Result<String, Report> { Ok(self.names[self.graph.edge_endpoints(edge)?.1].to_owned()) };
      let chosen = selection
        .chosen
        .iter()
        .map(|candidate| {
          Ok(format!(
            "{} -> {}",
            name(candidate.mv.pruned)?,
            name(candidate.mv.target)?
          ))
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let rejected = selection
        .rejected
        .iter()
        .map(|(&cause, &(count, _))| (cause, count))
        .collect();
      Ok((chosen, rejected))
    }
  }

  #[test]
  fn test_footprint_holds_the_path_the_ends_and_the_joined_neighbours() -> Result<(), Report> {
    let tree = Tree::new()?;
    let footprint = Footprint::new(&tree.graph, tree.candidate("A", "D", 1.0).mv, 0)?;
    assert_eq!(tree.names(&footprint.core), ["A", "B", "D", "p", "w", "x", "y", "z"]);
    assert_eq!(tree.names(&footprint.endpoints), ["A", "B", "D", "p", "x", "z"]);
    // Below the polytomy `w`, its other children keep their edges and stay out of the footprint.
    let footprint = Footprint::new(&tree.graph, tree.candidate("z", "F", 1.0).mv, 0)?;
    assert_eq!(tree.names(&footprint.core), ["F", "r", "v", "w", "z"]);
    let widened = Footprint::new(&tree.graph, tree.candidate("z", "F", 1.0).mv, 1)?;
    assert_eq!(
      tree.names(&widened.widened),
      ["D", "E", "F", "r", "t2", "u", "v", "w", "y", "z"]
    );
    Ok(())
  }

  #[test]
  fn test_select_rejects_by_cause() -> Result<(), Report> {
    let tree = Tree::new()?;
    // B hangs from `x`, the parent of the chosen move.
    let endpoint = [tree.candidate("A", "D", 3.0), tree.candidate("B", "C", 2.0)];
    assert_eq!(
      tree.selected(&endpoint, 0)?,
      (vec!["A -> D".to_owned()], vec![(Rejection::Endpoint, 1)])
    );
    // The paths of both moves pass `w`, which neither moves.
    let interior = [tree.candidate("A", "D", 3.0), tree.candidate("K", "G", 2.0)];
    assert_eq!(
      tree.selected(&interior, 0)?,
      (vec!["A -> D".to_owned()], vec![(Rejection::Interior, 1)])
    );
    // A move inside the subtree of a chosen move, and a chosen move inside the subtree of a candidate.
    let inside = [tree.candidate("y", "F", 3.0), tree.candidate("A", "N", 2.0)];
    assert_eq!(
      tree.selected(&inside, 0)?,
      (vec!["y -> F".to_owned()], vec![(Rejection::Nested, 1)])
    );
    let around = [tree.candidate("A", "N", 3.0), tree.candidate("y", "F", 2.0)];
    assert_eq!(
      tree.selected(&around, 0)?,
      (vec!["A -> N".to_owned()], vec![(Rejection::Nested, 1)])
    );
    // Footprints one edge apart: compatible at margin zero, not at margin one.
    let near = [tree.candidate("D", "C", 3.0), tree.candidate("K", "M", 2.0)];
    assert_eq!(tree.selected(&near, 0)?.0, ["D -> C", "K -> M"]);
    assert_eq!(
      tree.selected(&near, 1)?,
      (vec!["D -> C".to_owned()], vec![(Rejection::Margin, 1)])
    );
    Ok(())
  }

  #[test]
  fn test_select_takes_a_lower_place_of_a_subtree_whose_best_place_is_blocked() -> Result<(), Report> {
    let tree = Tree::new()?;
    let candidates = [
      tree.candidate("A", "D", 5.0),
      // The best place of G shares `z` with the chosen move, its next place does not; its third is never needed.
      tree.candidate("G", "E", 4.0),
      tree.candidate("G", "F", 3.0),
      tree.candidate("G", "M", 2.0),
    ];
    assert_eq!(
      tree.selected(&candidates, 0)?,
      (
        vec!["A -> D".to_owned(), "G -> F".to_owned()],
        vec![(Rejection::SubtreeMoved, 1), (Rejection::Endpoint, 1)]
      )
    );
    Ok(())
  }

  fn gains(gains: &[f64]) -> Vec<Candidate> {
    let tree = Tree::new().unwrap();
    gains.iter().map(|&gain| tree.candidate("A", "D", gain)).collect()
  }

  #[test]
  fn test_accept_by_halving_accepts_the_whole_batch_when_it_reaches_the_best_gain() -> Result<(), Report> {
    let chosen = gains(&[3.0, 2.0, 1.0]);
    let (attempts, accepted) = accept_by_halving(&chosen, 1e-6, |batch| Ok(batch.iter().map(|c| c.gain).sum()))?;
    assert_eq!((attempts.len(), accepted), (1, Some(3)));
    Ok(())
  }

  #[test]
  fn test_accept_by_halving_halves_until_the_interaction_stops_costing() -> Result<(), Report> {
    // Moves gain alone, but any batch of more than two loses 10.
    let chosen = gains(&[3.0, 2.0, 1.0, 1.0, 0.5]);
    let realise = |batch: &[Candidate]| -> Result<f64, Report> {
      let sum: f64 = batch.iter().map(|c| c.gain).sum();
      Ok(if batch.len() > 2 { sum - 10.0 } else { sum })
    };
    let (attempts, accepted) = accept_by_halving(&chosen, 1e-6, realise)?;
    assert_eq!(attempts.iter().map(|a| a.moves).collect_vec(), [5, 3, 2]);
    assert_eq!(accepted, Some(2));
    Ok(())
  }

  #[test]
  fn test_accept_by_halving_rolls_back_when_even_the_best_move_falls_short() -> Result<(), Report> {
    let chosen = gains(&[3.0, 2.0, 1.0, 1.0]);
    let (attempts, accepted) = accept_by_halving(&chosen, 1e-6, |_| Ok(-1.0))?;
    assert_eq!(attempts.iter().map(|a| a.moves).collect_vec(), [4, 2, 1]);
    assert_eq!(accepted, None);
    // Within the tolerance of the best gain is enough.
    let (_, accepted) = accept_by_halving(&chosen, 1e-6, |_| Ok(3.0 - 1e-7))?;
    assert_eq!(accepted, Some(4));
    assert_eq!(accept_by_halving(&[], 1e-6, |_| Ok(0.0))?.1, None);
    Ok(())
  }

  #[test]
  fn test_throttle_is_due_once_per_interval() {
    let start = std::time::Instant::now();
    let every = std::time::Duration::from_secs(10);
    let mut throttle = super::Throttle::new(every, start);
    let at = |seconds: u64| start + std::time::Duration::from_secs(seconds);
    let due = [1, 9, 10, 11, 19, 21, 35].map(|seconds| throttle.due(at(seconds)));
    assert_eq!(due, [false, false, true, false, false, true, true]);
  }

  #[rstest::rstest]
  #[case::zero(0.0)]
  #[case::loss_within_the_tolerance(-0.0005)]
  #[case::not_finite(f64::NAN)]
  #[trace]
  fn test_accept_by_halving_rejects_a_batch_that_does_not_gain(#[case] realised: f64) -> Result<(), Report> {
    let chosen = gains(&[0.0004]);
    let (attempts, accepted) = accept_by_halving(&chosen, 1e-3, |_| Ok(realised))?;
    assert_eq!((attempts.len(), accepted), (1, None));
    Ok(())
  }

  #[test]
  fn test_accept_by_halving_halves_a_batch_that_loses_within_the_tolerance() -> Result<(), Report> {
    let chosen = gains(&[0.0008, 0.0006, 0.0004]);
    let realise = |batch: &[Candidate]| -> Result<f64, Report> { Ok(if batch.len() > 2 { -0.0001 } else { 0.0012 }) };
    let (attempts, accepted) = accept_by_halving(&chosen, 1e-3, realise)?;
    assert_eq!(attempts.iter().map(|a| a.moves).collect_vec(), [3, 2]);
    assert_eq!(accepted, Some(2));
    Ok(())
  }
}
