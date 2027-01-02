//! Likelihood of a subtree attached at a place in the tree other than its own, from the messages of the tree.
//!
//! An attachment splits an edge `a -> b` at a new vertex `x` and hangs the subtree below `x`. The log-likelihood of the
//! resulting tree is the product at `x` of three messages with the prior: the message from the rest of the tree at `a`,
//! propagated to `x`; the message of the subtree of `b`, propagated to `x`; and the message of the attached subtree at
//! its root `s`, propagated along the pendant edge. The product takes the states of `a` as the reference of `x`. The
//! message of `s` keeps the states of `s` as its reference, translated by the key: the positions where the states of
//! `s` and `a` differ.

#[cfg(test)]
use crate::alphabet::alphabet::Alphabet;
use crate::gtr::expanding_bracket::{SearchRange, minimize_with_expanding_bracket};
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::optimize::dispatch::optimal_branch_length;
use crate::partition::marginal::sparse::forward::DIVISION_FROM;
use crate::partition::marginal::sparse::message::{ProfileSpace, propagate_raw, walk_phase};
use crate::partition::marginal::sparse::message::{SiteRow, SiteRows};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::PathStates;
#[cfg(test)]
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::marginal::sparse::path_states::ReferenceSeq;
use crate::partition::marginal::sparse::primitive_profile::{detail_scope, scope, with_context};
use crate::partition::marginal::sparse::vertex::{
  FactorSide, SaturationGuard, Vertex, VertexFactor, fold_saturated_at, inherited_composition,
  vertex_log_lh_with_sequence, vertex_product_with_sequence, vertex_site_rows,
};
#[cfg(test)]
use crate::partition::marginal::sparse::vertex::EXACT_UNDERFLOW_GAP;
pub(crate) use crate::partition::marginal::sparse::vertex::divisor_spread;
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::optimize::sparse::{GroupedSiteContributions, PartitionContribution};
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::{
  FitchSeqDistribution, SharedProfiles, SparseNodeObs, SparseSeqDistribution,
};
use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward};
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2, aview1};
use smallvec::SmallVec;
use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_report;

/// A message arriving at the vertex of an attachment, with its side and the length that separates it from the vertex.
#[derive(Clone, Copy)]
pub(crate) struct Arm<'a> {
  pub(crate) message: &'a SparseSeqDistribution,
  pub(crate) side: FactorSide<'a>,
  pub(crate) length: f64,
}

/// The vertex of an attachment: the node whose states index the product, with the observation through which it collects
/// the messages of the whole tree, built once for every product at the node.
pub(crate) struct Frame<'a> {
  pub(crate) partition: &'a PartitionMarginalSparse,
  pub(crate) states: &'a PathStates<'a>,
  #[cfg_attr(
    not(test),
    expect(dead_code, reason = "read only by the vertex products of the tests")
  )]
  pub(crate) gtr: &'a GTR,
  pub(crate) key: GraphNodeKey,
  obs: Arc<SparseNodeObs>,
}

impl<'a> Frame<'a> {
  pub(crate) fn new(
    partition: &'a PartitionMarginalSparse,
    states: &'a PathStates<'a>,
    gtr: &'a GTR,
    key: GraphNodeKey,
  ) -> Result<Self, Report> {
    let obs = Arc::new(collecting_obs(partition, states, key)?);
    Ok(Self {
      partition,
      states,
      gtr,
      key,
      obs,
    })
  }
}

/// Cached propagated message of a fitted arm and its `divisor_spread`.
type CachedArm = (Arc<SparseSeqDistribution>, f64);

/// Cached polytomy full product (all fitted arms in log space) and its saturation safety guard.
///
/// The hub product is built under `guard`, so any visit whose combined divisor + carried spreads
/// satisfy `guard.allows_reuse(s_ex + s_target + s_carried)` can safely derive `outside` in O(1)
/// factors without losing any non-saturated state.
struct CachedHub {
  full: Arc<SparseSeqDistribution>,
  guard: SaturationGuard,
}

/// Cached per-node incident steps in deterministic order (parent first if any, then children).
type CachedSteps = Arc<[Step]>;

/// Per-partition round-level cache shared across all walks of one SPR round.
///
/// Every entry depends only on the static tree, branch lengths, and pass messages of the round,
/// and is populated lazily so local rounds only touch the nodes and edges they visit.
#[derive(Default)]
pub(crate) struct SearchCache {
  node_steps: RefCell<NodeMap<CachedSteps>>,
  frame_obs: RefCell<NodeMap<Arc<SparseNodeObs>>>,
  prop_backward: RefCell<EdgeMap<CachedArm>>,
  prop_forward: RefCell<EdgeMap<CachedArm>>,
  /// Cached `LogProbability` product of all fitted arms at a node with degree >= `division_from`.
  /// `Some(None)` marks a node where at least one arm has non-finite spread or log-likelihood so
  /// walks fall back to the direct product path.
  hub_full: RefCell<NodeMap<Option<CachedHub>>>,
  #[cfg(test)]
  hub_hits: std::cell::Cell<usize>,
  #[cfg(test)]
  hub_margin_fallbacks: std::cell::Cell<usize>,
  #[cfg(test)]
  safety_margin_cap: Option<f64>,
}

impl SearchCache {
  pub(crate) fn new() -> Self {
    Self::default()
  }

  #[cfg(test)]
  pub(crate) fn with_safety_margin_cap(cap: f64) -> Self {
    Self {
      safety_margin_cap: Some(cap),
      ..Self::default()
    }
  }

  #[cfg(test)]
  pub(crate) fn hub_stats(&self) -> (usize, usize) {
    (self.hub_hits.get(), self.hub_margin_fallbacks.get())
  }
}

/// Validates that `parts` is non-empty, shares one `total_length`, and that every partition follows
/// the entire graph. Called before sibling classification or placement walks so partial-inheritance
/// graphs return a clean error rather than indexing missing edge/node observations.
pub(crate) fn validate_placement_partitions(parts: &[PartitionMessages<'_>]) -> Result<(), Report> {
  let Some(first) = parts.first() else {
    return Err(make_internal_report!("A placement needs at least one partition"));
  };
  if parts
    .iter()
    .any(|part| part.partition.total_length != first.partition.total_length)
  {
    return Err(make_internal_report!(
      "The partitions of one placement take different total lengths"
    ));
  }
  if parts.iter().any(|part| !part.partition.inheritance().is_all()) {
    return Err(make_internal_report!(
      "A placement does not support partitions that follow part of the graph"
    ));
  }
  Ok(())
}

/// Per-parent equivalence plan for observationally identical leaf siblings.
#[derive(Clone)]
struct ParentSiblings {
  /// Duplicate leaf edges `[e_2, ..., e_k]` skipped as `pruned` in `candidates_for_edges`.
  skip_as_pruned: BTreeSet<GraphEdgeKey>,
  /// All incident steps of this parent with duplicate leaf targets `[e_2, ..., e_k]` removed.
  primary_targets: CachedSteps,
  /// For each primary representative `e_1` of a class of size >= 2, its second representative step
  /// `Step::Down(child_2, e_2)`, visited only when `pruned == e_1`.
  backup_for_primary: BTreeMap<GraphEdgeKey, Step>,
}

/// Lazy per-parent deduplication of observationally identical leaf siblings hanging from the same parent.
///
/// Leaf children of the same parent with identical branch length, state changes, missingness, gaps,
/// and leaf messages have identical individual placement scores both as pruned subtrees and as walk
/// targets, and share their parent in `Footprint::core`/`endpoints` so at most one can be selected
/// in a round.
///
/// Under a bounded `shortlist`, omitting duplicate equivalent targets is an intentional search-diversity
/// heuristic: rather than letting identical copies of one tree fill multiple shortlist slots, it frees
/// those slots for distinct candidate placements to reach length fitting.
pub(crate) struct SiblingEquivalence<'a> {
  graph: &'a Graph,
  lengths: &'a EdgeMap<f64>,
  parts: &'a [PartitionMessages<'a>],
  by_parent: RefCell<NodeMap<Arc<ParentSiblings>>>,
}

type VariableSig = Vec<(usize, AsciiChar, SmallVec<[u64; 4]>)>;

#[derive(Ord, PartialOrd, Eq, PartialEq)]
struct PartLeafSig<'a> {
  parsimony_changes: &'a [(usize, AsciiChar, AsciiChar)],
  edge_changes: &'a [(usize, AsciiChar, AsciiChar)],
  child_no_data: &'a [(usize, usize)],
  gaps: &'a [(usize, usize)],
  log_lh_bits: u64,
  variable: VariableSig,
}

#[derive(Ord, PartialOrd, Eq, PartialEq)]
struct LeafSig<'a> {
  length_bits: u64,
  parts: Vec<PartLeafSig<'a>>,
}

fn shared_profiles_bit_eq(a: &SharedProfiles, b: &SharedProfiles) -> bool {
  a.len() == b.len()
    && izip!(a.iter(), b.iter()).all(|(x, y)| {
      x.state == y.state
        && x.dis.len() == y.dis.len()
        && izip!(&x.dis, &y.dis).all(|(u, v)| u.to_bits() == v.to_bits())
    })
}

fn node_steps_of(graph: &Graph, node_key: GraphNodeKey) -> Result<CachedSteps, Report> {
  let mut steps = vec![];
  if let Some((_, edge)) = graph.node_parent(node_key)? {
    steps.push(Step::Up(edge));
  }
  let node = graph
    .get_node(node_key)
    .ok_or_else(|| make_internal_report!("Node {node_key} is not in the graph"))?;
  steps.extend(
    graph
      .children_keys_of(node)
      .map(|(child, edge)| Step::Down(child, edge)),
  );
  Ok(Arc::from(steps))
}

impl<'a> SiblingEquivalence<'a> {
  pub(crate) fn new(graph: &'a Graph, lengths: &'a EdgeMap<f64>, parts: &'a [PartitionMessages<'a>]) -> Self {
    Self {
      graph,
      lengths,
      parts,
      by_parent: RefCell::new(NodeMap::new()),
    }
  }

  fn parent_plan(&self, parent: GraphNodeKey) -> Result<Arc<ParentSiblings>, Report> {
    if let Some(cached) = self.by_parent.borrow().get(parent) {
      return Ok(Arc::clone(cached));
    }
    let all_steps = node_steps_of(self.graph, parent)?;
    let mut leaves: Vec<(GraphNodeKey, GraphEdgeKey)> = all_steps
      .iter()
      .filter_map(|&step| match step {
        Step::Down(child, edge) if self.graph.get_node(child).is_some_and(|n| n.is_leaf()) => Some((child, edge)),
        _ => None,
      })
      .collect();

    let mut skip_as_pruned = BTreeSet::new();
    let mut backup_for_primary = BTreeMap::new();
    if leaves.len() >= 2 {
      leaves.sort_unstable_by_key(|&(_, edge)| edge);
      let mut buckets: BTreeMap<LeafSig<'_>, Vec<(GraphNodeKey, GraphEdgeKey)>> = BTreeMap::new();
      'leaf: for (child, edge) in leaves {
        let Some(&length) = self.lengths.get(edge) else {
          continue;
        };
        let mut part_sigs = Vec::with_capacity(self.parts.len());
        for part in self.parts {
          let (Some(back), Some(obs)) = (part.backward.get(edge), part.partition.obs_nodes().get(child)) else {
            continue 'leaf;
          };
          let msg = &back.msg_to_parent;
          if !msg.shared.ranged.is_empty() {
            continue 'leaf;
          }
          let variable = msg
            .variable
            .iter()
            .map(|(&pos, site)| (pos, site.state, site.dis.iter().map(|v| v.to_bits()).collect()))
            .collect();
          part_sigs.push(PartLeafSig {
            parsimony_changes: part.states.parsimony_changes(child),
            edge_changes: part.states.edge_changes(child),
            child_no_data: &back.child_no_data,
            gaps: &obs.ranges.gaps,
            log_lh_bits: msg.log_lh.value().to_bits(),
            variable,
          });
        }
        let sig = LeafSig {
          length_bits: length.to_bits(),
          parts: part_sigs,
        };
        let group = buckets.entry(sig).or_default();
        if let Some(&(_, rep)) = group.first() {
          let defaults_match = self.parts.iter().all(|part| {
            shared_profiles_bit_eq(
              &part.backward[&edge].msg_to_parent.shared.default,
              &part.backward[&rep].msg_to_parent.shared.default,
            )
          });
          if !defaults_match {
            continue;
          }
        }
        group.push((child, edge));
      }

      for group in buckets.into_values() {
        if group.len() < 2 {
          continue;
        }
        let (_, primary) = group[0];
        let (second_child, second_edge) = group[1];
        skip_as_pruned.extend(group[1..].iter().map(|&(_, edge)| edge));
        backup_for_primary.insert(primary, Step::Down(second_child, second_edge));
      }
    }

    let primary_targets = if skip_as_pruned.is_empty() {
      all_steps
    } else {
      Arc::from(
        all_steps
          .iter()
          .copied()
          .filter(|step| !skip_as_pruned.contains(&step.edge()))
          .collect::<Vec<_>>(),
      )
    };
    let plan = Arc::new(ParentSiblings {
      skip_as_pruned,
      primary_targets,
      backup_for_primary,
    });
    self.by_parent.borrow_mut().insert(parent, Arc::clone(&plan));
    Ok(plan)
  }

  pub(crate) fn skip_pruned(&self, edge: GraphEdgeKey) -> Result<bool, Report> {
    let Ok((parent, child)) = self.graph.edge_endpoints(edge) else {
      return Ok(false);
    };
    if !self.graph.get_node(child).is_some_and(|n| n.is_leaf()) {
      return Ok(false);
    }
    Ok(self.parent_plan(parent)?.skip_as_pruned.contains(&edge))
  }

  /// Representative incident steps of `node` for `walk_costs`, omitting duplicate leaf siblings
  /// (and substituting the second representative when `pruned` is a primary representative).
  fn target_steps(&self, node: GraphNodeKey, pruned: GraphEdgeKey) -> Result<(CachedSteps, Option<Step>), Report> {
    let plan = self.parent_plan(node)?;
    let backup = plan.backup_for_primary.get(&pruned).copied();
    Ok((Arc::clone(&plan.primary_targets), backup))
  }

  #[cfg(test)]
  pub(crate) fn skip_target(&self, edge: GraphEdgeKey, pruned: GraphEdgeKey) -> Result<bool, Report> {
    let Ok((parent, child)) = self.graph.edge_endpoints(edge) else {
      return Ok(false);
    };
    if !self.graph.get_node(child).is_some_and(|n| n.is_leaf()) {
      return Ok(false);
    }
    let plan = self.parent_plan(parent)?;
    if !plan.skip_as_pruned.contains(&edge) {
      return Ok(false);
    }
    Ok(plan.backup_for_primary.get(&pruned).is_none_or(|step| step.edge() != edge))
  }
}

/// An arm propagated to the vertex of its frame, ready to enter a product there.
struct Propagated<'a> {
  message: SparseSeqDistribution,
  side: FactorSide<'a>,
}

impl Propagated<'_> {
  fn factor(&self) -> VertexFactor<'_> {
    VertexFactor::new(&self.message, self.side)
  }
}

impl<'a> Arm<'a> {
  fn propagate(&self, partition: &PartitionMarginalSparse, gtr: &GTR) -> Propagated<'a> {
    Propagated {
      message: propagate_message(partition, gtr, self.message, self.length),
      side: self.side,
    }
  }
}

fn propagate_message(
  partition: &PartitionMarginalSparse,
  gtr: &GTR,
  message: &SparseSeqDistribution,
  length: f64,
) -> SparseSeqDistribution {
  let length = fix_branch_length(partition.total_length, length);
  propagate_raw(&gtr.expQt(length).t().to_owned(), message)
}

/// The product of factors at the vertex of the frame.
///
/// Nothing is left out: where a factor has no data the product takes it as the identity, so a position that only one
/// side has data at keeps that side's evidence, and a position that no side has data at gives the prior and no
/// likelihood. The rows of the result therefore stand for every position, whichever side the walk later uses them on.
fn product(
  frame: &Frame<'_>,
  factors: &[VertexFactor<'_>],
  weight: Option<&Array1<f64>>,
  space: ProfileSpace,
  saturated_below: Option<f64>,
) -> Result<SparseSeqDistribution, Report> {
  let vertex = Vertex {
    partition: frame.partition,
    states: frame.states,
    key: frame.key,
    obs: &frame.obs,
    no_data: &[],
    read_through: &[],
  };
  vertex_product_with_sequence(
    &vertex,
    &ReferenceSeq(frame.states.node(frame.key)),
    factors,
    weight,
    space,
    saturated_below,
  )
}

/// The product of the arms at the vertex of the frame, each propagated to it.
#[cfg(test)]
fn product_of_arms(
  frame: &Frame<'_>,
  arms: &[Arm<'_>],
  weight: Option<&Array1<f64>>,
) -> Result<SparseSeqDistribution, Report> {
  let propagated = arms
    .iter()
    .map(|arm| arm.propagate(frame.partition, frame.gtr))
    .collect::<Vec<_>>();
  let factors = propagated.iter().map(Propagated::factor).collect::<Vec<_>>();
  product(frame, &factors, weight, ProfileSpace::Probability, None)
}

/// The log-likelihood of the tree whose messages arrive at the vertex: the product of the propagated arms with the
/// prior.
#[cfg(test)]
pub(crate) fn vertex_log_lh(frame: &Frame<'_>, arms: &[Arm<'_>]) -> Result<LogLh, Report> {
  Ok(product_of_arms(frame, arms, Some(frame.gtr.pi()))?.log_lh)
}

/// The message at the vertex of the frame of everything its arms describe, without the prior.
#[cfg(test)]
pub(crate) fn outgoing(frame: &Frame<'_>, arms: &[Arm<'_>]) -> Result<SparseSeqDistribution, Report> {
  product_of_arms(frame, arms, None)
}

/// The observation of a vertex that collects the messages of the whole tree: it has a state at every position where
/// the tree has one, so the positions where the node itself has none, unknown or gapped, count with the state it
/// inherits, read through deletions. Only sequence that no ancestor has, gained by an insertion below, stays gapped.
///
/// A deleted range may not stay gapped as in the passes, which add the evidence from beyond the deletion apart from
/// the product (`fn unobserved_log_lh()`): at a placement that evidence arrives in the ranged rows of the arms, which
/// must enter the product as ranges.
fn collecting_obs(
  partition: &PartitionMarginalSparse,
  states: &PathStates<'_>,
  key: GraphNodeKey,
) -> Result<SparseNodeObs, Report> {
  let own = &partition.obs_nodes()[&key];
  scope("ReadThrough", own.ranges.non_char.len(), || {
    let (composition, gained, _inherited) =
      inherited_composition(partition, states, key, own, &own.ranges.non_char)?;
    Ok(SparseNodeObs {
      ranges: ObservationRanges::new(vec![], gained),
      composition,
      fitch: FitchSeqDistribution::default(),
    })
  })
}

/// The key of a message that crosses an edge into the child or the parent: the key extended by the substitutions of
/// the edge, as the states of the new vertex. Positions where the new vertex has the state of the message leave the key.
pub(crate) fn cross_key(
  key: &[(usize, AsciiChar, AsciiChar)],
  changes: impl IntoIterator<Item = (usize, AsciiChar, AsciiChar)>,
) -> Vec<(usize, AsciiChar, AsciiChar)> {
  // `changes` give (position, state before crossing, state after crossing).
  let mut changes = changes.into_iter().collect::<Vec<_>>();
  // Stable, so that an indel keeps precedence over a substitution at the same position.
  changes.sort_by_key(|&(pos, _, _)| pos);
  changes.dedup_by_key(|&mut (pos, _, _)| pos);
  let mut merged = Vec::with_capacity(key.len() + changes.len());
  let (mut i, mut j) = (0, 0);
  while i < key.len() || j < changes.len() {
    let next_key = key.get(i).map(|&(pos, _, _)| pos);
    let next_change = changes.get(j).map(|&(pos, _, _)| pos);
    match (next_key, next_change) {
      (Some(a), Some(b)) if a == b => {
        let (pos, _, remote) = key[i];
        let (_, _, after) = changes[j];
        if after != remote {
          merged.push((pos, after, remote));
        }
        i += 1;
        j += 1;
      },
      (Some(a), Some(b)) if a < b => {
        merged.push(key[i]);
        i += 1;
      },
      (Some(_), None) => {
        merged.push(key[i]);
        i += 1;
      },
      _ => {
        let (pos, before, after) = changes[j];
        if after != before {
          merged.push((pos, after, before));
        }
        j += 1;
      },
    }
  }
  merged
}

/// The changes of states when crossing the edge into `child` from the child to the parent: `(position, child state,
/// parent state)`, read through deletions.
pub(crate) fn up_changes(states: &PathStates<'_>, child: GraphNodeKey) -> Vec<(usize, AsciiChar, AsciiChar)> {
  states
    .edge_changes(child)
    .iter()
    .map(|&(pos, parent, child)| (pos, child, parent))
    .collect()
}

/// The changes of the states when crossing the edge into `child` from the parent to the child, as `fn cross_key()`
/// takes them.
pub(crate) fn down_changes(states: &PathStates<'_>, child: GraphNodeKey) -> Vec<(usize, AsciiChar, AsciiChar)> {
  states.edge_changes(child).to_vec()
}

fn up_parsimony_changes(states: &PathStates<'_>, child: GraphNodeKey) -> Vec<(usize, AsciiChar, AsciiChar)> {
  states
    .parsimony_changes(child)
    .iter()
    .map(|&(pos, parent, child)| (pos, child, parent))
    .collect()
}

/// A walk over the places a pruned subtree can be attached at, scoring each from the messages of the fitted tree.
///
/// The subtree below the edge `pruned` is taken out. At every node it reaches, the walk builds the message of
/// everything on the side it came from (`fn outgoing()`), scores the attachment at the middle of the edge it is about
/// to cross, and crosses it. The messages of the sides it does not enter are those of the fitted tree, which the
/// pruning leaves unchanged.
pub(crate) struct Walk<'a> {
  pub(crate) graph: &'a Graph,
  pub(crate) partition: &'a PartitionMarginalSparse,
  pub(crate) states: &'a PathStates<'a>,
  pub(crate) gtr: &'a GTR,
  pub(crate) lengths: &'a EdgeMap<f64>,
  pub(crate) backward: &'a EdgeMap<SparseEdgeBackward>,
  pub(crate) forward: &'a EdgeMap<SparseEdgeForward>,
  pub(crate) pruned: GraphEdgeKey,
}

/// A place the walk scored: the edge it splits, the lengths it was scored at, the log-likelihood of the tree it gives,
/// and the substitutions that attaching the subtree there costs under parsimony.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Placement {
  pub(crate) target: GraphEdgeKey,
  pub(crate) lengths: Lengths,
  pub(crate) log_lh: LogLh,
  #[cfg(test)]
  pub(crate) cost: usize,
}

/// The three lengths at the vertex of an attachment: from the parent end of the split edge, to its child end, and of
/// the pendant edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Lengths {
  pub(crate) above: f64,
  pub(crate) below: f64,
  pub(crate) pendant: f64,
}

/// The lengths at which a place is first scored, from the parsimony split of its substitutions. A position where the
/// subtree differs from the near end of the edge only is a substitution between the near end and the vertex, and one
/// where it differs from the far end only is one between the vertex and the far end; the other changes of the edge,
/// where the subtree has no data or differs from both ends, count half on each side. The edge is split in proportion,
/// at its middle if it has no changes. The pendant takes the substitutions that the attachment costs per site the
/// subtree has data at, or its own length if it has data at none.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ParsimonySplit {
  near_only: usize,
  far_only: usize,
  changes: usize,
  cost: usize,
}

impl ParsimonySplit {
  /// The split of the substitutions of several partitions at one place, which share its lengths.
  fn add(&mut self, other: &Self) {
    self.near_only += other.near_only;
    self.far_only += other.far_only;
    self.changes += other.changes;
    self.cost += other.cost;
  }

  pub(crate) fn new(
    near: &[(usize, AsciiChar, AsciiChar)],
    far: &[(usize, AsciiChar, AsciiChar)],
    changes: usize,
    no_data: &[(usize, usize)],
  ) -> Self {
    let (mut i, mut j) = (0, 0);
    let (mut near_only, mut far_only, mut cost) = (0, 0, 0);
    while i < near.len() || j < far.len() {
      let order = match (near.get(i), far.get(j)) {
        (Some(a), Some(b)) => a.0.cmp(&b.0),
        (Some(_), None) => Ordering::Less,
        _ => Ordering::Greater,
      };
      let (pos, counter) = match order {
        Ordering::Less => {
          i += 1;
          (near[i - 1].0, &mut near_only)
        },
        Ordering::Greater => {
          j += 1;
          (far[j - 1].0, &mut far_only)
        },
        Ordering::Equal => {
          i += 1;
          j += 1;
          (near[i - 1].0, &mut cost)
        },
      };
      if !range_contains(no_data, pos) {
        *counter += 1;
      }
    }
    Self {
      near_only,
      far_only,
      changes,
      cost,
    }
  }

  /// The lengths from the near end and to the far end of an edge of `length`, and of the pendant edge.
  pub(crate) fn lengths(&self, length: f64, own_pendant: f64, sites_with_data: usize) -> (f64, f64, f64) {
    let near_fraction = if self.changes == 0 {
      0.5
    } else {
      let shared = self
        .changes
        .saturating_sub(self.near_only + self.far_only)
        .to_f64_exact();
      ((self.near_only.to_f64_exact() + shared / 2.0) / self.changes.to_f64_exact()).clamp(0.0, 1.0)
    };
    let pendant = if sites_with_data == 0 {
      own_pendant
    } else {
      self.cost.to_f64_exact() / sites_with_data.to_f64_exact()
    };
    (length * near_fraction, length * (1.0 - near_fraction), pendant)
  }
}

/// The rows at the vertex of the frame of the product of the factors, unpropagated.
fn rows_at(frame: &Frame<'_>, factors: &[VertexFactor<'_>]) -> Result<SiteRows, Report> {
  let vertex = Vertex {
    partition: frame.partition,
    states: frame.states,
    key: frame.key,
    obs: &frame.obs,
    no_data: &[],
    read_through: &[],
  };
  vertex_site_rows(&vertex, &ReferenceSeq(frame.states.node(frame.key)), factors)
}

/// How far a fit of lengths goes, and which shortlisted places a search fits at all.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FitSettings {
  /// The most rounds of a fit; a round that gains less than `tolerance` ends it earlier.
  pub(crate) rounds: usize,
  pub(crate) tolerance: f64,
  /// The tolerance on the split of two arms in a ridge step.
  pub(crate) ridge_tolerance: f64,
  /// Where the parsimony split puts no change on one arm, attach at that end: keep the arm at zero, fit the pendant
  /// alone, and fit all three lengths only if sliding the attachment into the edge gains (`fn slide_slope()`).
  /// Places that attach at the same node this way give one tree, and only the best of them is fitted.
  pub(crate) zero_arms: bool,
  /// Only shortlisted places whose score at the starting lengths reaches this are fitted.
  pub(crate) fit_above: f64,
}

/// What the zero-arm shortcut did, gathered by `fn Placements::fitted_with` while an audit is on; test-only.
#[cfg(test)]
#[derive(Clone, Debug, Default)]
pub(crate) struct ZeroArmAudit {
  /// Shortlisted places that reach `fit_above`.
  pub(crate) shortlisted: usize,
  /// Of those, places dropped because a better one attaches at the same node.
  pub(crate) merged: usize,
  /// Places fitted at a node, and of those the ones whose slope into their edge is positive, which get a full fit.
  pub(crate) shortcut: usize,
  pub(crate) opened: usize,
  /// Places fitted with all three arms from the start.
  pub(crate) full: usize,
  /// For every place kept at its node: the full fit's score minus the shortcut's, both summed over
  /// partitions at the fit's settings, the precise full fit's score minus the shortcut's, and the precise full
  /// fit's score.
  pub(crate) shortfalls: Vec<(f64, f64, f64)>,
  /// For every place attached at a node: the slope of sliding into its edge, and a difference quotient of it.
  pub(crate) slopes: Vec<(f64, f64)>,
  /// For every place kept at its node: its shortfall against the precise full fit, the slope, the zero arm, other arm and
  /// pendant at the node, and the same three of the precise full fit.
  pub(crate) shut: Vec<(f64, f64, [f64; 3], [f64; 3])>,
  /// Time in the shortcut fits and in the full fits of the same places.
  pub(crate) shortcut_time: std::time::Duration,
  pub(crate) full_time: std::time::Duration,
}

#[cfg(test)]
thread_local! {
  static ZERO_ARM_AUDIT: RefCell<Option<ZeroArmAudit>> = const { RefCell::new(None) };
}

/// Runs `run` with the zero-arm audit on and returns what it gathered.
#[cfg(test)]
pub(crate) fn audit_zero_arms<T>(run: impl FnOnce() -> T) -> (T, ZeroArmAudit) {
  ZERO_ARM_AUDIT.with(|audit| *audit.borrow_mut() = Some(ZeroArmAudit::default()));
  let result = run();
  let audit = ZERO_ARM_AUDIT
    .with(|audit| audit.borrow_mut().take())
    .unwrap_or_default();
  (result, audit)
}

#[cfg(test)]
fn with_audit(record: impl FnOnce(&mut ZeroArmAudit)) {
  ZERO_ARM_AUDIT.with(|audit| {
    if let Some(audit) = audit.borrow_mut().as_mut() {
      record(audit);
    }
  });
}

#[cfg(test)]
fn auditing() -> bool {
  ZERO_ARM_AUDIT.with(|audit| audit.borrow().is_some())
}

#[cfg(test)]
thread_local! {
  static RESCORE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
pub(crate) fn rescoring_fitted<T>(run: impl FnOnce() -> T) -> T {
  RESCORE.with(|flag| flag.set(true));
  let result = run();
  RESCORE.with(|flag| flag.set(false));
  result
}

#[cfg(test)]
fn rescoring() -> bool {
  RESCORE.with(std::cell::Cell::get)
}

#[cfg(test)]
thread_local! {
  static NO_INTERNING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
  static INTERNED_AWAY: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
  static SATURATED_AWAY: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
  static EXPLICIT_AWAY: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
  static NO_CLIPPING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
pub(crate) fn take_explicit_away() -> usize {
  EXPLICIT_AWAY.with(|count| count.replace(0))
}

#[cfg(test)]
pub(crate) fn without_clipping<T>(run: impl FnOnce() -> T) -> T {
  NO_CLIPPING.with(|flag| flag.set(true));
  let result = run();
  NO_CLIPPING.with(|flag| flag.set(false));
  result
}

fn clip_saturated() -> bool {
  #[cfg(test)]
  if NO_CLIPPING.with(std::cell::Cell::get) {
    return false;
  }
  intern_full_products()
}

#[cfg(test)]
pub(crate) fn take_saturated_away() -> usize {
  SATURATED_AWAY.with(|count| count.replace(0))
}

#[cfg(test)]
pub(crate) fn saturated_winner(row: &[f64], spread: f64) -> Option<usize> {
  crate::partition::marginal::sparse::vertex::saturated_winner_at(row, EXACT_UNDERFLOW_GAP - spread)
}

#[cfg(test)]
pub(crate) fn fold_saturated(
  full: &mut SparseSeqDistribution,
  spread: f64,
  sequence: &dyn NodeSeq,
  alphabet: &Alphabet,
) {
  let dropped = fold_saturated_at(full, EXACT_UNDERFLOW_GAP - spread, &[], sequence, alphabet);
  EXPLICIT_AWAY.with(|count| count.set(count.get() + dropped));
}

#[cfg(test)]
pub(crate) fn take_interned_away() -> usize {
  crate::partition::marginal::sparse::message::take_log_interned_away() + INTERNED_AWAY.with(|count| count.replace(0))
}

#[cfg(test)]
pub(crate) fn without_interning<T>(run: impl FnOnce() -> T) -> T {
  NO_INTERNING.with(|flag| flag.set(true));
  let result = crate::partition::marginal::sparse::message::without_log_interning(run);
  NO_INTERNING.with(|flag| flag.set(false));
  result
}

fn intern_full_products() -> bool {
  #[cfg(test)]
  if NO_INTERNING.with(std::cell::Cell::get) {
    return false;
  }
  true
}

/// The derivative of the summed log-likelihood of the rows as the attachment slides along the edge, arm `grow`
/// lengthening and arm `shrink` shortening by the same amount: the derivative by the length of `grow` minus that by
/// the length of `shrink`. Each comes from the coefficients of the arm in the rate eigenbasis, as in the per-arm fit.
fn slide_slope(parts: &[FitPart<'_>], lengths: &[Option<f64>; 3], grow: usize, shrink: usize) -> f64 {
  let total_length = parts.first().map_or(0, |part| part.partition.total_length);
  parts
    .iter()
    .map(|part| {
      let rates = part.gtr.rate_eigvals();
      let transitions = lengths
        .iter()
        .map(|length| length.map(|length| part.gtr.expQt(fix_branch_length(total_length, length)).t().to_owned()))
        .collect::<Vec<_>>();
      // The derivative of the log-likelihood of the row by the length of `arm`.
      let derivative = |row: &SiteRow, arm: usize| {
        let mut outside = part.gtr.pi().clone();
        for (other, (profile, transition)) in izip!(&row.profiles, &transitions).enumerate() {
          if other != arm {
            outside *= &propagated(transition.as_ref(), profile);
          }
        }
        let coefficients = aview1(&row.profiles[arm]).dot(part.gtr.v()) * outside.dot(&part.gtr.v_inv().t());
        // At the length the transitions use, which keeps a zero length at the shortest one.
        let length = fix_branch_length(total_length, lengths[arm].unwrap_or(0.0));
        let (value, slope) = izip!(&coefficients, &rates).fold((0.0, 0.0), |(value, slope), (&c, &rate)| {
          let term = c * (rate * length).exp();
          (value + term, slope + rate * term)
        });
        slope / value
      };
      part
        .rows
        .rows
        .iter()
        .map(|row| row.count * (derivative(row, grow) - derivative(row, shrink)))
        .sum::<f64>()
    })
    .sum()
}

/// The summed log-likelihood of the rows of every partition at `lengths`.
fn fit_score(parts: &[FitPart<'_>], lengths: &[Option<f64>]) -> f64 {
  parts
    .iter()
    .map(|part| {
      let transitions = lengths
        .iter()
        .map(|length| {
          length.map(|length| {
            part
              .gtr
              .expQt(fix_branch_length(part.partition.total_length, length))
              .t()
              .to_owned()
          })
        })
        .collect::<Vec<_>>();
      rows_log_lh(part.gtr, part.rows, &transitions, &[])
    })
    .sum()
}

impl FitSettings {
  /// Fits to convergence, every shortlisted place, all three lengths.
  #[cfg(test)]
  pub(crate) const PRECISE: Self = Self {
    rounds: 20,
    tolerance: 1e-9,
    ridge_tolerance: 1e-6,
    zero_arms: false,
    fit_above: f64::NEG_INFINITY,
  };
}

/// The rows of one partition at a place or a stay, with the model that propagates them.
struct FitPart<'a> {
  partition: &'a PartitionMarginalSparse,
  gtr: &'a GTR,
  rows: &'a SiteRows,
}

/// The lengths of the arms of the rows, from `start`, with the `free` ones fitted to the log-likelihood summed over the
/// partitions, which share the lengths. An arm without a length is already at the vertex and is not propagated.
///
/// Each round solves every free arm in turn as one edge by the solver of `optimize`, from the contributions of every
/// partition: between the unpropagated rows of the arm and the product of the prior with the other arms propagated
/// along their current lengths. Two arms can trade off against each other: where the data hardly tell on which side of
/// the vertex the changes lie, their sum is well determined and their split much less, so coordinate steps alone
/// zigzag along the ridge. The two arms of a split edge are the common case, but an arm at zero leaves the other two on
/// such a ridge. Each round therefore also moves along the ridge of every pair of free arms, with the sum of the two
/// lengths fixed.
///
/// The fit returns the best lengths it met, the start included, so that fitting never makes a place worse on the rows.
/// No free arm becomes shorter than its `minimum`. Every partition takes the total length of all, so they propagate
/// a length alike.
fn fit_lengths(
  parts: &[FitPart<'_>],
  start: &[Option<f64>],
  free: &[usize],
  minimum: &[f64],
  settings: &FitSettings,
) -> Result<Vec<Option<f64>>, Report> {
  with_context("fit", free.len(), || {
    scope("Fit", free.len(), || {
      let Some(first) = parts.first() else {
        return Ok(start.to_vec());
      };
      let total_length = first.partition.total_length;
      let transition = |gtr: &GTR, length: f64| gtr.expQt(fix_branch_length(total_length, length)).t().to_owned();
      let transitions_at = |lengths: &[Option<f64>]| {
        parts
          .iter()
          .map(|part| {
            lengths
              .iter()
              .map(|length| length.map(|length| transition(part.gtr, length)))
              .collect::<Vec<_>>()
          })
          .collect::<Vec<_>>()
      };
      // The summed log-likelihood, with the transitions of some arms overridden in every partition.
      let score_of = |transitions: &[Vec<Option<Array2<f64>>>], overrides: &[Vec<(usize, Array2<f64>)>]| -> f64 {
        detail_scope("Trials", parts.iter().map(|p| p.rows.rows.len()).sum(), || {
          izip!(parts, transitions, overrides)
            .map(|(part, transitions, overrides)| {
              let overrides = overrides
                .iter()
                .map(|(arm, transition)| (*arm, transition))
                .collect::<Vec<_>>();
              rows_log_lh(part.gtr, part.rows, transitions, &overrides)
            })
            .sum()
        })
      };
      let unchanged = parts.iter().map(|_| vec![]).collect::<Vec<_>>();
      let mut lengths = start.to_vec();
      let mut transitions = transitions_at(&lengths);
      let mut score = score_of(&transitions, &unchanged);
      let mut best = (score, lengths.clone());
      for _ in 0..settings.rounds {
        for &arm in free {
          let contributions = detail_scope("Contributions", parts.len(), || {
            izip!(parts, &transitions)
              .map(|(part, transitions)| {
                let mut grouped = GroupedSiteContributions::with_capacity(part.rows.rows.len());
                for row in &part.rows.rows {
                  let mut outside = part.gtr.pi().clone();
                  for (other, (profile, transition)) in izip!(&row.profiles, transitions).enumerate() {
                    if other != arm {
                      outside *= &propagated(transition.as_ref(), profile);
                    }
                  }
                  grouped.add(
                    row.count,
                    aview1(&row.profiles[arm]).dot(part.gtr.v()) * outside.dot(&part.gtr.v_inv().t()),
                  );
                }
                OptimizationContribution::Sparse(PartitionContribution::new(grouped.into_vec(), part.gtr))
              })
              .collect::<Vec<_>>()
          });
          let length =
            optimal_branch_length(&contributions, lengths[arm].unwrap_or(0.0), total_length)?.max(minimum[arm]);
          lengths[arm] = Some(length);
          for (part, transitions) in izip!(parts, &mut transitions) {
            transitions[arm] = Some(transition(part.gtr, length));
          }
        }
        for (a, b) in free.iter().copied().tuple_combinations() {
          let (Some(length_a), Some(length_b)) = (lengths[a], lengths[b]) else {
            continue;
          };
          let sum = length_a + length_b;
          if sum <= 0.0 || minimum[a] + minimum[b] >= sum {
            continue;
          }
          detail_scope("Ridge", parts.iter().map(|p| p.rows.rows.len()).sum(), || {
            let split = |fraction: f64| {
              parts
                .iter()
                .map(|part| {
                  vec![
                    (a, transition(part.gtr, sum * fraction)),
                    (b, transition(part.gtr, sum * (1.0 - fraction))),
                  ]
                })
                .collect::<Vec<_>>()
            };
            let range = SearchRange {
              lower: minimum[a] / sum,
              upper: 1.0 - minimum[b] / sum,
              step: RIDGE_STEP,
              abs_tol: settings.ridge_tolerance,
            };
            let found = minimize_with_expanding_bracket(&range, length_a / sum, |fraction| {
              Ok(-score_of(&transitions, &split(fraction)))
            })?;
            if -found.cost > score_of(&transitions, &unchanged) {
              lengths[a] = Some(sum * found.x);
              lengths[b] = Some(sum * (1.0 - found.x));
              for (transitions, overrides) in izip!(&mut transitions, split(found.x)) {
                for (arm, transition) in overrides {
                  transitions[arm] = Some(transition);
                }
              }
            }
            Ok::<_, Report>(())
          })?;
        }
        let next = score_of(&transitions, &unchanged);
        if next > best.0 {
          best = (next, lengths.clone());
        }
        let gain = next - score;
        score = next;
        if gain < settings.tolerance {
          break;
        }
      }
      Ok(best.1)
    })
  })
}

/// The first step and the tolerance of the position of the vertex along a split edge, as fractions of its length.
const RIDGE_STEP: f64 = 0.05;

/// A row propagated along its arm, or the row itself for an arm at the vertex.
fn propagated(transition: Option<&Array2<f64>>, profile: &[f64]) -> Array1<f64> {
  match transition {
    Some(transition) => transition.dot(&aview1(profile)),
    None => aview1(profile).to_owned(),
  }
}

/// The log-likelihood of the rows of one partition with every arm propagated by its transition, or by the overriding
/// one.
fn rows_log_lh(
  gtr: &GTR,
  rows: &SiteRows,
  transitions: &[Option<Array2<f64>>],
  overrides: &[(usize, &Array2<f64>)],
) -> f64 {
  rows.log_lh
    + rows
      .rows
      .iter()
      .map(|row| {
        let mut product = gtr.pi().clone();
        for (arm, (transition, profile)) in izip!(transitions, &row.profiles).enumerate() {
          let transition = overrides
            .iter()
            .find(|&&(at, _)| at == arm)
            .map_or(transition.as_ref(), |&(_, transition)| Some(transition));
          product *= &propagated(transition, profile);
        }
        row.count * product.sum().ln()
      })
      .sum::<f64>()
}

/// The candidates that score the given edges and cross the paths that reach them. Paths share their beginnings, so the
/// climb from each edge stops at the first edge already marked.
/// The edges crossed to reach the selected `PlaceCost` indices, together with those selected edges.
fn reaching_indices(costs: &[PlaceCost], indices: impl IntoIterator<Item = usize>) -> Candidates {
  let mut score = BTreeSet::new();
  let mut cross = BTreeSet::new();
  for index in indices {
    let place = &costs[index];
    score.insert(place.edge);
    let mut next = Some(place);
    while let Some(on_path) = next {
      if !cross.insert(on_path.edge) {
        break;
      }
      next = on_path.before.map(|prev| &costs[prev]);
    }
  }
  Candidates::Edges { score, cross }
}

/// The edges the walk is asked for, so that it builds no message it does not need.
enum Candidates {
  #[cfg(test)]
  All,
  Edges {
    /// The edges whose place is scored.
    score: BTreeSet<GraphEdgeKey>,
    /// Those, and the edges of the paths that reach them, which are crossed to carry the messages.
    cross: BTreeSet<GraphEdgeKey>,
  },
}

impl Candidates {
  fn crossed(&self, edge: GraphEdgeKey) -> bool {
    match self {
      #[cfg(test)]
      Self::All => true,
      Self::Edges { cross, .. } => cross.contains(&edge),
    }
  }

  fn scored(&self, edge: GraphEdgeKey) -> bool {
    match self {
      #[cfg(test)]
      Self::All => true,
      Self::Edges { score, .. } => score.contains(&edge),
    }
  }
}

/// A neighbour of a node, and the edge that leads to it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Step {
  /// The parent of the node, whose message holds rows over every position.
  Up(GraphEdgeKey),
  /// A child of the node.
  Down(GraphNodeKey, GraphEdgeKey),
}

impl Step {
  const fn edge(self) -> GraphEdgeKey {
    match self {
      Self::Up(edge) | Self::Down(_, edge) => edge,
    }
  }
}

/// The message the walk carries: it describes everything behind the node it reached.
struct Carried {
  message: SparseSeqDistribution,
  /// The node whose states index its rows.
  at: GraphNodeKey,
  /// The positions where the states of the node the walk reached and of `at` differ.
  key: Vec<(usize, AsciiChar, AsciiChar)>,
}

/// The parsimony cost of a place, as the first pass of the filter finds it, with the split of its substitutions.
struct PlaceCost {
  edge: GraphEdgeKey,
  cost: usize,
  split: ParsimonySplit,
  /// Whether the walk crosses the edge from its parent end, so that the near end of the split is the parent end.
  downward: bool,
  /// The index, among the costs, of the place whose edge the walk crossed to reach this one; none next to the subtree.
  before: Option<usize>,
}

/// Metadata for a selected target derived once from `PlaceCost` and shared across scoring,
/// shortlisting, endpoint merging, and row-gathering fits.
#[derive(Clone, Copy)]
struct TargetInfo {
  cost_index: usize,
  lengths: Lengths,
  #[cfg(test)]
  cost: usize,
}

/// A side of the node a stay is fitted at: the fitted message of a neighbour, or, through a binary root, the message
/// of the other child of the root, read across both edges.
#[cfg(test)]
enum Side {
  Fitted(Step),
  Across {
    /// The other child of the root, whose message is read.
    remote: GraphNodeKey,
    /// The edge into it.
    edge: GraphEdgeKey,
    /// Its key at the node.
    key: Vec<(usize, AsciiChar, AsciiChar)>,
    /// The two edges that join through the root, the one at the node first.
    edges: Vec<GraphEdgeKey>,
  },
}

/// The stay with its lengths fitted: its log-likelihood and the arms of the node it is fitted at.
#[derive(Clone, Debug)]
#[cfg(test)]
pub(crate) struct FittedStay {
  pub(crate) log_lh: LogLh,
  pub(crate) arms: Vec<StayArm>,
}

/// An arm of a fitted stay: the edges it spans, two where it passes a binary root, its length, and whether the fit
/// was free to change it.
#[derive(Clone, Debug)]
#[cfg(test)]
pub(crate) struct StayArm {
  pub(crate) edges: Vec<GraphEdgeKey>,
  pub(crate) length: f64,
  pub(crate) free: bool,
}

#[cfg(test)]
impl StayArm {
  /// The length of each of its edges at the arm length `length`: across the root, split between the two edges in
  /// proportion to their lengths in `lengths`, with each at least `shortest`, the shortest length a propagation uses,
  /// where the arm allows: under a reversible model with the stationary prior at the root, only the sum counts.
  pub(crate) fn edge_lengths(&self, length: f64, lengths: &EdgeMap<f64>, shortest: f64) -> Vec<(GraphEdgeKey, f64)> {
    match self.edges[..] {
      [a, b] => {
        let total = lengths[&a] + lengths[&b];
        let share = if total > 0.0 { lengths[&a] / total } else { 0.5 };
        let at_a = if length >= 2.0 * shortest {
          (length * share).clamp(shortest, length - shortest)
        } else {
          length * share
        };
        vec![(a, at_a), (b, length - at_a)]
      },
      _ => self.edges.iter().map(|&edge| (edge, length)).collect(),
    }
  }
}

/// The walks of one pruned subtree in every partition of the data.
///
/// The partitions evolve independently on one tree with one set of branch lengths. The parsimony costs and splits of
/// a place are summed over them, so that the filter weighs the summed cost and every partition scores a place at the
/// same lengths; the log-likelihood of a place or a stay is the sum of theirs; and the fit of a length takes the
/// contributions of all of them. The walks visit the places in the same order, since they share the tree.
pub(crate) struct Placements<'a> {
  walks: Vec<Walk<'a>>,
  caches: Option<&'a [SearchCache]>,
  siblings: Option<&'a SiblingEquivalence<'a>>,
}

/// What one partition brings to a placement: its observations, the states its nodes are read by, its model and its
/// messages over the tree that all partitions share.
#[derive(Clone, Copy)]
pub(crate) struct PartitionMessages<'a> {
  pub(crate) partition: &'a PartitionMarginalSparse,
  pub(crate) states: &'a PathStates<'a>,
  pub(crate) gtr: &'a GTR,
  pub(crate) backward: &'a EdgeMap<SparseEdgeBackward>,
  pub(crate) forward: &'a EdgeMap<SparseEdgeForward>,
}

impl<'a> Placements<'a> {
  /// The placements of the subtree below `pruned` on the tree `graph` with the branch lengths `lengths`, which every
  /// partition shares. The partitions must take one total length, which sets the shortest length a propagation uses,
  /// and every site of each must follow the whole tree: a segment that follows only part of it, as in a network, is
  /// not supported yet.
  #[cfg(test)]
  pub(crate) fn new(
    graph: &'a Graph,
    lengths: &'a EdgeMap<f64>,
    pruned: GraphEdgeKey,
    parts: &[PartitionMessages<'a>],
  ) -> Result<Self, Report> {
    Self::with_cache(graph, lengths, pruned, parts, None, None)
  }

  /// Like [`Self::new`], sharing round-level caches and optional sibling leaf deduplication across walks.
  pub(crate) fn with_cache(
    graph: &'a Graph,
    lengths: &'a EdgeMap<f64>,
    pruned: GraphEdgeKey,
    parts: &[PartitionMessages<'a>],
    caches: Option<&'a [SearchCache]>,
    siblings: Option<&'a SiblingEquivalence<'a>>,
  ) -> Result<Self, Report> {
    validate_placement_partitions(parts)?;
    if let Some(caches) = caches
      && caches.len() != parts.len()
    {
      return Err(make_internal_report!(
        "SearchCache count ({}) does not match partition count ({})",
        caches.len(),
        parts.len()
      ));
    }
    let walks = parts
      .iter()
      .map(|part| Walk {
        graph,
        partition: part.partition,
        states: part.states,
        gtr: part.gtr,
        lengths,
        backward: part.backward,
        forward: part.forward,
        pruned,
      })
      .collect();
    Ok(Self {
      walks,
      caches,
      siblings,
    })
  }

  /// Every place within the radius, scored at the parsimony split of its substitutions summed over the partitions.
  #[cfg(test)]
  pub(crate) fn scores(&self, radius: usize) -> Result<Vec<Placement>, Report> {
    self.scores_dividing_from(radius, DIVISION_FROM)
  }

  /// The same, dividing at every node with at least `division_from` arms besides the subtree.
  #[cfg(test)]
  pub(crate) fn scores_dividing_from(&self, radius: usize, division_from: usize) -> Result<Vec<Placement>, Report> {
    let costs = self.costs(radius)?;
    let targets = self.all_targets(&costs);
    self.scored(radius, &Candidates::All, division_from, &targets)
  }

  /// The places whose summed parsimony cost is within `slack` of the cheapest move, as `fn scores()` scores them.
  #[cfg(test)]
  pub(crate) fn scores_within_slack(&self, radius: usize, slack: usize) -> Result<Vec<Placement>, Report> {
    let costs = self.costs(radius)?;
    let Some((candidates, targets)) = self.select_within_slack(&costs, slack)? else {
      return Ok(vec![]);
    };
    self.scored(radius, &candidates, DIVISION_FROM, &targets)
  }

  /// The places within the slack, of which the best `shortlist` by their score are scored again with their three
  /// lengths fitted to the summed log-likelihood, from the parsimony split. The walks first gather the rows of every
  /// partition at the shortlisted places, the fit takes them together, and the walks then score the fitted lengths with
  /// their products. The fitted places come back best first.
  #[cfg(test)]
  pub(crate) fn fitted(&self, radius: usize, slack: usize, shortlist: usize) -> Result<Vec<Placement>, Report> {
    self.fitted_with(radius, slack, shortlist, &FitSettings::PRECISE)
  }

  /// The same, with the fit as `settings` asks: places below `fit_above` at their starting lengths are not fitted,
  /// and with `zero_arms` a place that attaches at a node is fitted by its pendant, once per node.
  pub(crate) fn fitted_with(
    &self,
    radius: usize,
    slack: usize,
    shortlist: usize,
    settings: &FitSettings,
  ) -> Result<Vec<Placement>, Report> {
    let costs = self.costs(radius)?;
    let Some((candidates, targets)) = self.select_within_slack(&costs, slack)? else {
      return Ok(vec![]);
    };
    let mut places = self.scored(radius, &candidates, DIVISION_FROM, &targets)?;
    places.sort_by(|a, b| b.log_lh.value().total_cmp(&a.log_lh.value()));
    let graph = self.walks[0].graph;
    // The node a place attaches at when its parsimony split puts no change on one arm.
    let mut node_of = BTreeMap::new();
    let mut nodes = BTreeSet::new();
    let mut shortlisted_indices = Vec::with_capacity(shortlist.min(places.len()));
    for place in places.iter().take(shortlist) {
      if place.log_lh.value() < settings.fit_above {
        break;
      }
      #[cfg(test)]
      with_audit(|audit| audit.shortlisted += 1);
      let info = *targets
        .get(&place.target)
        .ok_or_else(|| make_internal_report!("A shortlisted place has no target metadata"))?;
      if settings.zero_arms {
        let (upper, lower) = graph.edge_endpoints(place.target)?;
        let node = if info.lengths.above <= 0.0 {
          Some(upper)
        } else if info.lengths.below <= 0.0 {
          Some(lower)
        } else {
          None
        };
        if let Some(node) = node {
          // Places that attach at the same node give one tree: the best of them stands for it.
          if !nodes.insert(node) {
            #[cfg(test)]
            with_audit(|audit| audit.merged += 1);
            continue;
          }
          node_of.insert(place.target, node);
        }
      }
      shortlisted_indices.push(info.cost_index);
    }
    if shortlisted_indices.is_empty() {
      return Ok(vec![]);
    }
    let candidates = reaching_indices(&costs, shortlisted_indices);
    // The rows only: the scores at the starting lengths are those above.
    let gathered = self
      .walks
      .iter()
      .enumerate()
      .map(|(index, walk)| {
        let cache = self.caches.map(|c| &c[index]);
        walk
          .scored_at(radius, &candidates, DIVISION_FROM, &targets, true, cache)?
          .into_iter()
          .map(|scored| match scored {
            Scored::Rows {
              target,
              rows,
              near_is_above,
            } => Ok((target, rows, near_is_above)),
            Scored::Place(_) => Err(make_internal_report!(
              "A partition scored a place it was asked the rows of"
            )),
          })
          .collect::<Result<Vec<_>, Report>>()
      })
      .collect::<Result<Vec<_>, Report>>()?;
    let mut fitted = Vec::with_capacity(gathered[0].len());
    for (index, &(target, _, near_is_above)) in gathered[0].iter().enumerate() {
      let parts = izip!(&self.walks, &gathered)
        .map(|(walk, gathered)| match gathered.get(index) {
          Some((at_target, rows, _)) if *at_target == target => Ok(FitPart {
            partition: walk.partition,
            gtr: walk.gtr,
            rows,
          }),
          _ => Err(make_internal_report!(
            "The partitions give the rows of different places"
          )),
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let info = *targets
        .get(&target)
        .ok_or_else(|| make_internal_report!("A shortlisted place has no starting lengths"))?;
      let Lengths { above, below, pendant } = info.lengths;
      let (near, far) = if near_is_above { (above, below) } else { (below, above) };
      let start = [Some(near), Some(far), Some(pendant)];
      let zero_arm = match node_of.get(&target) {
        Some(_) if near <= 0.0 => Some((0, 1)),
        Some(_) if far <= 0.0 => Some((1, 0)),
        _ => None,
      };
      let fit = if let Some((zero, other)) = zero_arm {
        // Attached at a node: the pendant once per node, then all three lengths only where sliding the attachment
        // from the node into this edge gains.
        #[cfg(test)]
        let started = std::time::Instant::now();
        let mut at_node = start;
        at_node[2] = fit_lengths(&parts, &start, &[2], &[0.0; 3], settings)?[2];
        let slope = slide_slope(&parts, &at_node, zero, other);
        let opened = slope > 0.0;
        // A shut place keeps the attachment at the node with the edge as it is; the fit of branch lengths after the
        // round adjusts the edge to the subtree joined next to it.
        let fit = if opened {
          fit_lengths(&parts, &at_node, &[0, 1, 2], &[0.0; 3], settings)?
        } else {
          at_node.to_vec()
        };
        #[cfg(test)]
        if auditing() {
          let shortcut_time = started.elapsed();
          let started = std::time::Instant::now();
          let full = fit_lengths(&parts, &start, &[0, 1, 2], &[0.0; 3], settings)?;
          let full_time = started.elapsed();
          let precise = fit_lengths(&parts, &start, &[0, 1, 2], &[0.0; 3], &FitSettings::PRECISE)?;
          let shortcut_score = fit_score(&parts, &fit);
          let precise_score = fit_score(&parts, &precise);
          let shortfall = (
            fit_score(&parts, &full) - shortcut_score,
            precise_score - shortcut_score,
            precise_score,
          );
          // The slope against a difference quotient of the score along the slide.
          let step = 1e-6;
          let mut slid = at_node;
          slid[zero] = slid[zero].map(|length| length + step);
          slid[other] = slid[other].map(|length| length - step);
          // Only where the edge leaves room to slide past the shortest length.
          let quotient = if at_node[other].is_some_and(|length| length > 100.0 * step) {
            (fit_score(&parts, &slid) - fit_score(&parts, &at_node)) / step
          } else {
            slope
          };
          with_audit(|audit| {
            audit.shortcut += 1;
            audit.shortcut_time += shortcut_time;
            audit.full_time += full_time;
            audit.slopes.push((slope, quotient));
            if opened {
              audit.opened += 1;
            } else {
              let three = |lengths: &[Option<f64>]| {
                [
                  lengths[zero].unwrap_or(f64::NAN),
                  lengths[other].unwrap_or(f64::NAN),
                  lengths[2].unwrap_or(f64::NAN),
                ]
              };
              audit.shut.push((shortfall.1, slope, three(&at_node), three(&precise)));
              audit.shortfalls.push(shortfall);
            }
          });
        }
        fit
      } else {
        #[cfg(test)]
        with_audit(|audit| audit.full += 1);
        fit_lengths(&parts, &start, &[0, 1, 2], &[0.0; 3], settings)?
      };
      let [Some(near), Some(far), Some(pendant)] = fit[..] else {
        return Err(make_internal_report!("The fit of an attachment lost an arm"));
      };
      let (above, below) = if near_is_above { (near, far) } else { (far, near) };
      fitted.push(Placement {
        target,
        lengths: Lengths { above, below, pendant },
        log_lh: LogLh::new(fit_score(&parts, &fit)),
        #[cfg(test)]
        cost: info.cost,
      });
    }
    #[cfg(test)]
    if rescoring() {
      let rescored_targets: BTreeMap<GraphEdgeKey, TargetInfo> = fitted
        .iter()
        .map(|place| {
          let base = targets[&place.target];
          (
            place.target,
            TargetInfo {
              cost_index: base.cost_index,
              lengths: place.lengths,
              cost: base.cost,
            },
          )
        })
        .collect();
      let candidates = reaching_indices(&costs, rescored_targets.values().map(|info| info.cost_index));
      let mut rescored = self.scored(radius, &candidates, DIVISION_FROM, &rescored_targets)?;
      rescored.sort_by(|a, b| {
        b.log_lh
          .value()
          .total_cmp(&a.log_lh.value())
          .then_with(|| a.target.cmp(&b.target))
      });
      return Ok(rescored);
    }
    fitted.sort_by(|a, b| {
      b.log_lh
        .value()
        .total_cmp(&a.log_lh.value())
        .then_with(|| a.target.cmp(&b.target))
    });
    Ok(fitted)
  }

  /// The shortest length a propagation uses, which every partition shares.
  #[cfg(test)]
  pub(crate) fn shortest_length(&self) -> f64 {
    self.walks.first().map_or(0.0, Walk::shortest_length)
  }

  /// The log-likelihood of the tree as it is, summed over the partitions.
  #[cfg(test)]
  pub(crate) fn stay(&self) -> Result<LogLh, Report> {
    let mut log_lh = LogLh::new(0.0);
    for walk in &self.walks {
      log_lh += walk.stay()?;
    }
    Ok(log_lh)
  }

  /// The stay with the lengths fitted that the places it stands for would change, to the log-likelihood summed over
  /// the partitions; see `fn Walk::stay_sides()` for the node and the sides it is fitted at.
  #[cfg(test)]
  pub(crate) fn fitted_stay(&self) -> Result<FittedStay, Report> {
    let built = self
      .walks
      .iter()
      .map(Walk::stay_sides)
      .collect::<Result<Vec<_>, Report>>()?;
    let first = &self.walks[0];
    let sides = &built[0].1;
    let free = Walk::stay_free(sides);
    let start_lengths = sides.iter().map(|side| first.side_arm(side).length).collect::<Vec<_>>();
    let mut start = free.iter().map(|&index| Some(start_lengths[index])).collect::<Vec<_>>();
    // An arm across the root spans two edges, each at least the shortest length a propagation uses.
    let mut minimum = free
      .iter()
      .map(|&index| match sides[index] {
        Side::Fitted(_) => 0.0,
        Side::Across { .. } => 2.0 * first.shortest_length(),
      })
      .collect::<Vec<_>>();
    if free.len() < sides.len() {
      start.push(None);
      minimum.push(0.0);
    }
    let rows = izip!(&self.walks, &built)
      .map(|(walk, (hub, sides))| walk.stay_rows(*hub, sides, &free))
      .collect::<Result<Vec<_>, Report>>()?;
    let parts = izip!(&self.walks, &rows)
      .map(|(walk, rows)| FitPart {
        partition: walk.partition,
        gtr: walk.gtr,
        rows,
      })
      .collect::<Vec<_>>();
    let fitted = fit_lengths(
      &parts,
      &start,
      &(0..free.len()).collect::<Vec<_>>(),
      &minimum,
      &FitSettings::PRECISE,
    )?;
    let mut lengths = start_lengths;
    for (&index, length) in izip!(&free, fitted) {
      lengths[index] = length.ok_or_else(|| make_internal_report!("The fit of a stay lost an arm"))?;
    }
    let mut log_lh = LogLh::new(0.0);
    for (walk, (hub, sides)) in izip!(&self.walks, &built) {
      log_lh += walk.stay_log_lh(*hub, sides, &lengths)?;
    }
    Ok(FittedStay {
      log_lh,
      arms: izip!(sides, lengths)
        .enumerate()
        .map(|(index, (side, length))| StayArm {
          edges: match side {
            Side::Fitted(step) => vec![step.edge()],
            Side::Across { edges, .. } => edges.clone(),
          },
          length,
          free: free.contains(&index),
        })
        .collect(),
    })
  }

  /// The parsimony costs and splits of every place in the radius, summed over the partitions.
  fn costs(&self, radius: usize) -> Result<Vec<PlaceCost>, Report> {
    let mut summed: Option<Vec<PlaceCost>> = None;
    for (index, walk) in self.walks.iter().enumerate() {
      let cache = self.caches.map(|c| &c[index]);
      let costs = walk.costs(radius, self.siblings, cache)?;
      match &mut summed {
        None => summed = Some(costs),
        Some(summed) => {
          if summed.len() != costs.len() {
            return Err(make_internal_report!("The partitions reach different places"));
          }
          for (total, cost) in izip!(summed.iter_mut(), &costs) {
            if total.edge != cost.edge {
              return Err(make_internal_report!(
                "The partitions visit the places in different orders"
              ));
            }
            total.cost += cost.cost;
            total.split.add(&cost.split);
          }
        },
      }
    }
    Ok(summed.unwrap_or_default())
  }

  /// Derive target metadata for a single `PlaceCost`: starting lengths from the summed parsimony
  /// split and summed cost, paired with its index in `costs`.
  fn target_info(&self, place: &PlaceCost, cost_index: usize, sites_with_data: usize) -> TargetInfo {
    let first = &self.walks[0];
    let (near, far, pendant) = place.split.lengths(
      first.lengths[&place.edge],
      first.lengths[&first.pruned],
      sites_with_data,
    );
    let (above, below) = if place.downward { (near, far) } else { (far, near) };
    TargetInfo {
      cost_index,
      lengths: Lengths { above, below, pendant },
      #[cfg(test)]
      cost: place.cost,
    }
  }

  /// Metadata for every place in `costs`, used when scoring all places without filtering.
  #[cfg(test)]
  fn all_targets(&self, costs: &[PlaceCost]) -> BTreeMap<GraphEdgeKey, TargetInfo> {
    let sites_with_data = self.walks.iter().map(Walk::sites_with_data).sum();
    costs
      .iter()
      .enumerate()
      .map(|(index, place)| (place.edge, self.target_info(place, index, sites_with_data)))
      .collect()
  }

  /// Select the candidates within `slack` of the cheapest non-stay move by summed cost, together
  /// with their reaching paths and per-target metadata (computing starting lengths only for
  /// selected targets).
  fn select_within_slack(
    &self,
    costs: &[PlaceCost],
    slack: usize,
  ) -> Result<Option<(Candidates, BTreeMap<GraphEdgeKey, TargetInfo>)>, Report> {
    let stays = self.walks[0].stays(self.caches.map(|c| &c[0]))?;
    let Some(best) = costs
      .iter()
      .filter(|place| !stays.contains(&place.edge))
      .map(|place| place.cost)
      .min()
    else {
      return Ok(None);
    };
    let cutoff = best.saturating_add(slack);
    let sites_with_data = self.walks.iter().map(Walk::sites_with_data).sum();
    let mut selected_indices = Vec::new();
    let mut targets = BTreeMap::new();
    for (index, place) in costs.iter().enumerate() {
      if place.cost <= cutoff && !stays.contains(&place.edge) {
        selected_indices.push(index);
        targets.insert(place.edge, self.target_info(place, index, sites_with_data));
      }
    }
    Ok(Some((reaching_indices(costs, selected_indices), targets)))
  }

  /// The candidate places scored in every partition at the lengths in `targets`, their
  /// log-likelihoods summed and costs read directly from `targets`.
  fn scored(
    &self,
    radius: usize,
    candidates: &Candidates,
    division_from: usize,
    targets: &BTreeMap<GraphEdgeKey, TargetInfo>,
  ) -> Result<Vec<Placement>, Report> {
    let mut summed: Option<Vec<Placement>> = None;
    for (index, walk) in self.walks.iter().enumerate() {
      let cache = self.caches.map(|c| &c[index]);
      let scored = walk
        .scored_at(radius, candidates, division_from, targets, false, cache)?
        .into_iter()
        .map(|scored| match scored {
          Scored::Place(place) => Ok(place),
          Scored::Rows { .. } => Err(make_internal_report!("A partition gave rows where a score was asked")),
        })
        .collect::<Result<Vec<_>, Report>>()?;
      match &mut summed {
        None => summed = Some(scored),
        Some(summed) => {
          if summed.len() != scored.len() {
            return Err(make_internal_report!("The partitions score different places"));
          }
          for (total, place) in izip!(summed.iter_mut(), scored) {
            if total.target != place.target {
              return Err(make_internal_report!(
                "The partitions score the places in different orders"
              ));
            }
            total.log_lh += place.log_lh;
          }
        },
      }
    }
    Ok(summed.unwrap_or_default())
  }
}

/// What stays the same over a walk.
struct Context<'a> {
  /// The root of the pruned subtree.
  subtree: GraphNodeKey,
  candidates: &'a Candidates,
  /// The starting lengths and summed cost of each selected place.
  targets: &'a BTreeMap<GraphEdgeKey, TargetInfo>,
  /// Whether each scored place gives the rows of its three messages, for the fit, instead of its score.
  collect_rows: bool,
  /// The edges whose places give back the tree as it is, which are not scored.
  stays: &'a [GraphEdgeKey],
  /// The number of arms besides the subtree from which a node divides each target out of one product.
  division_from: usize,
  /// Optional round-level cache shared across all walks of one SPR round.
  cache: Option<&'a SearchCache>,
}

/// An arm entering a node visit: either owned (for uncached tests or a carried message) or cached.
enum VisitArm<'a> {
  Owned(Box<Propagated<'a>>),
  Cached(Arc<SparseSeqDistribution>, FactorSide<'a>, f64),
}

impl VisitArm<'_> {
  fn factor(&self) -> VertexFactor<'_> {
    match self {
      Self::Owned(p) => p.factor(),
      Self::Cached(msg, side, _) => VertexFactor::new(msg, *side),
    }
  }

  fn spread(&self) -> f64 {
    match self {
      Self::Owned(p) => divisor_spread(&p.message),
      Self::Cached(_, _, spread) => *spread,
    }
  }
}

/// What one partition gives at a place it reaches: its score, or, for the fit, the rows of its three messages.
enum Scored {
  Place(Placement),
  /// The rows in the order the walk gives them: the side of the node it came from, the side of the target, and the
  /// subtree.
  Rows {
    target: GraphEdgeKey,
    rows: SiteRows,
    /// Whether the side the walk came from is the parent end of the split edge.
    near_is_above: bool,
  },
}

impl Walk<'_> {
  /// The places within `radius` edges of the place the subtree was pruned from, each scored at the parsimony split of
  /// its substitutions.
  #[cfg(test)]
  pub(crate) fn scores(&self, radius: usize) -> Result<Vec<Placement>, Report> {
    self.alone()?.scores(radius)
  }

  /// The same, scoring only the places whose parsimony cost is within `slack` of the cheapest place in the radius,
  /// and carrying messages only along the paths that reach one.
  ///
  /// The cost of a place is read from the keys alone, so the first pass touches no message. Parsimony is not
  /// monotonic along the tree: a cheap place can lie behind an expensive one, so the first pass covers the whole
  /// radius before the second scores anything.
  #[cfg(test)]
  pub(crate) fn scores_within_slack(&self, radius: usize, slack: usize) -> Result<Vec<Placement>, Report> {
    self.alone()?.scores_within_slack(radius, slack)
  }

  /// The places within the slack, of which the best `shortlist` by their score come back with their three lengths
  /// fitted, best first.
  #[cfg(test)]
  pub(crate) fn fitted(&self, radius: usize, slack: usize, shortlist: usize) -> Result<Vec<Placement>, Report> {
    self.alone()?.fitted(radius, slack, shortlist)
  }

  /// The places within the radius, as `fn scores()` gives them, dividing at every node with at least `division_from`
  /// arms besides the subtree: `0` divides wherever it can, `usize::MAX` never does.
  #[cfg(test)]
  pub(crate) fn scores_dividing_from(&self, radius: usize, division_from: usize) -> Result<Vec<Placement>, Report> {
    self.alone()?.scores_dividing_from(radius, division_from)
  }

  /// The stay with the lengths fitted that the places it stands for would change.
  #[cfg(test)]
  pub(crate) fn fitted_stay(&self) -> Result<FittedStay, Report> {
    self.alone()?.fitted_stay()
  }

  /// The placements of this partition alone.
  #[cfg(test)]
  fn alone(&self) -> Result<Placements<'_>, Report> {
    Placements::new(
      self.graph,
      self.lengths,
      self.pruned,
      &[PartitionMessages {
        partition: self.partition,
        states: self.states,
        gtr: self.gtr,
        backward: self.backward,
        forward: self.forward,
      }],
    )
  }

  /// The positions the subtree has data at, of which the pendant length takes its substitutions.
  fn sites_with_data(&self) -> usize {
    let no_data = &self.backward[&self.pruned].child_no_data;
    self
      .partition
      .length
      .saturating_sub(no_data.iter().map(|(start, end)| end - start).sum())
  }

  /// The parsimony cost of every place in the radius, each with the split of its substitutions and the place the walk
  /// crossed to reach its edge. It reads the keys only.
  fn costs(
    &self,
    radius: usize,
    siblings: Option<&SiblingEquivalence<'_>>,
    cache: Option<&SearchCache>,
  ) -> Result<Vec<PlaceCost>, Report> {
    with_context("parsimony", 0, || {
      scope("Parsimony", 1, || {
        let (parent, subtree) = self.graph.edge_endpoints(self.pruned)?;
        let key = cross_key(&[], up_parsimony_changes(self.states, subtree));
        let mut costs = vec![];
        self.walk_costs(parent, None, &key, None, radius, siblings, cache, &mut costs)?;
        Ok(costs)
      })
    })
  }

  #[expect(clippy::too_many_arguments, reason = "one frame of the parsimony cost walk")]
  fn walk_costs(
    &self,
    node: GraphNodeKey,
    came_from: Option<Step>,
    key: &[(usize, AsciiChar, AsciiChar)],
    before: Option<usize>,
    radius: usize,
    siblings: Option<&SiblingEquivalence<'_>>,
    cache: Option<&SearchCache>,
    costs: &mut Vec<PlaceCost>,
  ) -> Result<(), Report> {
    if radius == 0 {
      return Ok(());
    }
    let (steps, backup) = match siblings {
      Some(siblings) => siblings.target_steps(node, self.pruned)?,
      None => (self.steps_cached(node, cache)?, None),
    };
    for target in steps.iter().copied().chain(backup) {
      if Some(target) == came_from || target.edge() == self.pruned {
        continue;
      }
      let crossed = match target {
        Step::Up(_) => up_parsimony_changes(self.states, node),
        Step::Down(child, _) => self.states.parsimony_changes(child).to_vec(),
      };
      let n_changes = crossed.len();
      let next_key = cross_key(key, crossed);
      let split = ParsimonySplit::new(key, &next_key, n_changes, &self.backward[&self.pruned].child_no_data);
      let index = costs.len();
      costs.push(PlaceCost {
        edge: target.edge(),
        cost: split.cost,
        split,
        downward: matches!(target, Step::Down(..)),
        before,
      });
      let (next, back) = self.across(node, target)?;
      self.walk_costs(next, Some(back), &next_key, Some(index), radius - 1, siblings, cache, costs)?;
    }
    Ok(())
  }

  /// The candidate places within the radius scored in this partition at the lengths in `targets`,
  /// in the order the walk visits them, which is the same in every partition.
  fn scored_at(
    &self,
    radius: usize,
    candidates: &Candidates,
    division_from: usize,
    targets: &BTreeMap<GraphEdgeKey, TargetInfo>,
    collect_rows: bool,
    cache: Option<&SearchCache>,
  ) -> Result<Vec<Scored>, Report> {
    let (parent, subtree) = self.graph.edge_endpoints(self.pruned)?;
    let key = cross_key(&[], up_changes(self.states, subtree));
    let context = Context {
      subtree,
      candidates,
      targets,
      collect_rows,
      stays: &self.stays(cache)?,
      division_from,
      cache,
    };
    let mut places = vec![];
    self.visit(parent, None, None, &key, &context, radius, &mut places)?;
    Ok(places)
  }

  /// The states of the node the walk leaves, read through the states of the one the step reaches.
  fn crossed(&self, node: GraphNodeKey, step: Step) -> Vec<(usize, AsciiChar, AsciiChar)> {
    match step {
      Step::Up(_) => up_changes(self.states, node),
      Step::Down(child, _) => down_changes(self.states, child),
    }
  }

  /// The node a step reaches, and the step that leads back.
  fn across(&self, node: GraphNodeKey, step: Step) -> Result<(GraphNodeKey, Step), Report> {
    Ok(match step {
      Step::Up(edge) => (self.graph.get_source_node_key(edge)?, Step::Down(node, edge)),
      Step::Down(child, edge) => (child, Step::Up(edge)),
    })
  }

  /// Scores every edge out of `node` but the one the walk came from, then crosses each of them.
  ///
  /// Walk traversal owns target order, path keys, radius and recursion; outside-message construction
  /// (`for_each_outside_message`) owns cached-hub reuse, fresh full-product division and direct
  /// multiplication, streaming one `(target, outside)` pair at a time into `step_into`.
  #[expect(clippy::too_many_arguments, reason = "one frame of the walk")]
  fn visit(
    &self,
    node: GraphNodeKey,
    came_from: Option<Step>,
    carried: Option<&Carried>,
    key: &[(usize, AsciiChar, AsciiChar)],
    context: &Context<'_>,
    radius: usize,
    places: &mut Vec<Scored>,
  ) -> Result<(), Report> {
    if radius == 0 {
      return Ok(());
    }
    let steps = self.steps_cached(node, context.cache)?;
    let targets: Vec<Step> = steps
      .iter()
      .copied()
      .filter(|&step| Some(step) != came_from && step.edge() != self.pruned && context.candidates.crossed(step.edge()))
      .collect();
    if targets.is_empty() {
      return Ok(());
    }
    let frame = with_context("walk", 0, || self.frame_cached(node, context.cache))?;
    self.for_each_outside_message(
      node,
      &frame,
      &steps,
      &targets,
      came_from,
      carried,
      context,
      |target, outside| self.step_into(node, &frame, target, outside, key, context, radius, places),
    )
  }

  /// Streams one `(target, outside)` message per edge in `targets` (in the exact order of `targets`),
  /// choosing among cached-hub reuse (single-target shortcut or shared full-product division),
  /// fresh full-product division, and direct multiplication while keeping every non-target side's
  /// evidence in the product and retaining only one `outside` message at a time.
  #[expect(clippy::too_many_arguments, reason = "outside-message builder for one node visit")]
  fn for_each_outside_message(
    &self,
    node: GraphNodeKey,
    frame: &Frame<'_>,
    steps: &[Step],
    targets: &[Step],
    came_from: Option<Step>,
    carried: Option<&Carried>,
    context: &Context<'_>,
    mut on_target: impl FnMut(Step, SparseSeqDistribution) -> Result<(), Report>,
  ) -> Result<(), Report> {
    let carried_prop = match carried {
      Some(carried) => Some(with_context("walk", 1, || {
        Ok::<_, Report>(
          self
            .carried_arm(carried, node, came_from, 1.0)?
            .propagate(self.partition, self.gtr),
        )
      })?),
      None => None,
    };

    if context.division_from < usize::MAX
      && steps.len() >= context.division_from
      && let Some((hub_full, hub_guard)) = self.cached_hub_full(node, frame, steps, context.cache)?
    {
      let excluded_step = match came_from {
        Some(from) => from,
        None => steps
          .iter()
          .copied()
          .find(|step| step.edge() == self.pruned)
          .ok_or_else(|| make_internal_report!("Pruned edge {} not found at node {node}", self.pruned))?,
      };
      let (excluded_msg, excluded_spread) = self.cached_fitted_arm(excluded_step, context.cache);
      let excluded_side = self.fitted_side(excluded_step);
      let carried_spread = carried_prop.as_ref().map_or(0.0, |cp| divisor_spread(&cp.message));
      let target_arms: Vec<(Step, CachedArm)> = targets
        .iter()
        .copied()
        .map(|target| (target, self.cached_fitted_arm(target, context.cache)))
        .collect();
      let target_spread = target_arms.iter().map(|(_, (_, s))| *s).fold(0.0, f64::max);
      if hub_guard.allows_reuse(excluded_spread + target_spread + carried_spread) {
        #[cfg(test)]
        if let Some(cache) = context.cache {
          cache.hub_hits.set(cache.hub_hits.get() + 1);
        }
        if target_arms.len() == 1 {
          let (target, (target_msg, _)) = &target_arms[0];
          let target = *target;
          let target_side = self.fitted_side(target);
          let mut factors = Vec::with_capacity(if carried_prop.is_some() { 4 } else { 3 });
          factors.push(VertexFactor::new(&hub_full, FactorSide::Vertex).in_log_space());
          factors.push(VertexFactor::new(&excluded_msg, excluded_side).divided());
          factors.push(VertexFactor::new(target_msg, target_side).divided());
          if let Some(cp) = &carried_prop {
            factors.push(cp.factor());
          }
          let final_guard = SaturationGuard::for_final(self.partition.fold, clip_saturated());
          let outside = walk_phase("division", node.as_usize(), || {
            with_context("division", factors.len(), || {
              product(
                frame,
                &factors,
                None,
                ProfileSpace::Probability,
                final_guard.clip_threshold(),
              )
            })
          })?;
          return on_target(target, outside);
        }
        let guard = SaturationGuard::for_divisible(
          self.partition.fold,
          target_spread,
          clip_saturated(),
          intern_full_products(),
        );
        let mut full_factors = Vec::with_capacity(if carried_prop.is_some() { 3 } else { 2 });
        full_factors.push(VertexFactor::new(&hub_full, FactorSide::Vertex).in_log_space());
        full_factors.push(VertexFactor::new(&excluded_msg, excluded_side).divided());
        if let Some(cp) = &carried_prop {
          full_factors.push(cp.factor());
        }
        let mut full = walk_phase("full product", node.as_usize(), || {
          with_context("full_product", full_factors.len(), || {
            product(
              frame,
              &full_factors,
              None,
              ProfileSpace::LogProbability,
              guard.clip_threshold(),
            )
          })
        })?;
        self.fold_full_product(node, frame, &mut full, guard);
        return self.divide_targets_from_full(
          node,
          frame,
          &full,
          target_arms
            .iter()
            .map(|(target, (msg, _))| (*target, VertexFactor::new(msg, self.fitted_side(*target)))),
          on_target,
        );
      }
      #[cfg(test)]
      if let Some(cache) = context.cache {
        cache.hub_margin_fallbacks.set(cache.hub_margin_fallbacks.get() + 1);
      }
    }

    // Fresh construction: include the carried side (if any) and every fitted side of `node` except
    // `came_from` and `self.pruned` (so filtered siblings still contribute evidence).
    let mut arms: Vec<(Option<Step>, VisitArm<'_>)> = vec![];
    if let Some(cp) = carried_prop {
      arms.push((None, VisitArm::Owned(Box::new(cp))));
    }
    for &step in steps {
      if Some(step) != came_from && step.edge() != self.pruned {
        if context.cache.is_some() {
          let (msg, spread) = self.cached_fitted_arm(step, context.cache);
          arms.push((Some(step), VisitArm::Cached(msg, self.fitted_side(step), spread)));
        } else {
          arms.push((
            Some(step),
            VisitArm::Owned(Box::new(with_context("walk", 1, || {
              self.fitted_arm(step, 1.0).propagate(self.partition, self.gtr)
            }))),
          ));
        }
      }
    }
    let target_positions: Vec<(usize, Step)> = targets
      .iter()
      .copied()
      .map(|target| {
        arms
          .iter()
          .position(|(step, _)| *step == Some(target))
          .map(|pos| (pos, target))
          .ok_or_else(|| make_internal_report!("Target edge {} missing from node {node} arms", target.edge()))
      })
      .collect::<Result<Vec<_>, Report>>()?;

    if targets.len() > 1 && arms.len() >= context.division_from {
      let factors = arms.iter().map(|(_, arm)| arm.factor()).collect::<Vec<_>>();
      let spread = target_positions
        .iter()
        .map(|&(pos, _)| arms[pos].1.spread())
        .fold(0.0, f64::max);
      let guard = SaturationGuard::for_divisible(
        self.partition.fold,
        spread,
        clip_saturated(),
        intern_full_products(),
      );
      // In log space, no state underflows, so that dividing out any one side is exact.
      let mut full = walk_phase("full product", node.as_usize(), || {
        with_context("full_product", factors.len(), || {
          product(
            frame,
            &factors,
            None,
            ProfileSpace::LogProbability,
            guard.clip_threshold(),
          )
        })
      })?;
      self.fold_full_product(node, frame, &mut full, guard);
      return self.divide_targets_from_full(
        node,
        frame,
        &full,
        target_positions.iter().map(|&(pos, target)| (target, arms[pos].1.factor())),
        on_target,
      );
    }

    let final_guard = SaturationGuard::for_final(self.partition.fold, clip_saturated());
    for (position, target) in target_positions {
      let factors = arms
        .iter()
        .enumerate()
        .filter(|&(other, _)| other != position)
        .map(|(_, (_, arm))| arm.factor())
        .collect::<Vec<_>>();
      let outside = walk_phase("narrow product", node.as_usize(), || {
        with_context("narrow_product", factors.len(), || {
          product(
            frame,
            &factors,
            None,
            ProfileSpace::Probability,
            final_guard.clip_threshold(),
          )
        })
      })?;
      on_target(target, outside)?;
    }
    Ok(())
  }

  /// Shared target-division dispatch used by both cached-hub and fresh full-product strategies.
  fn divide_targets_from_full<'f>(
    &self,
    node: GraphNodeKey,
    frame: &Frame<'_>,
    full: &SparseSeqDistribution,
    targets: impl IntoIterator<Item = (Step, VertexFactor<'f>)>,
    mut on_target: impl FnMut(Step, SparseSeqDistribution) -> Result<(), Report>,
  ) -> Result<(), Report> {
    for (target, target_factor) in targets {
      let factors = [
        VertexFactor::new(full, FactorSide::Vertex).in_log_space(),
        target_factor.divided(),
      ];
      let outside = walk_phase("division", node.as_usize(), || {
        with_context("division", 2, || {
          product(frame, &factors, None, ProfileSpace::Probability, None)
        })
      })?;
      on_target(target, outside)?;
    }
    Ok(())
  }

  fn fold_full_product(
    &self,
    node: GraphNodeKey,
    frame: &Frame<'_>,
    full: &mut SparseSeqDistribution,
    guard: SaturationGuard,
  ) {
    let Some(threshold) = guard.fold_threshold() else {
      return;
    };
    #[cfg(test)]
    let before = full.shared.ranged.len();
    with_context("full_product", 0, || {
      scope("FoldSaturated", full.variable.len(), || {
        let dropped = fold_saturated_at(
          full,
          threshold,
          &frame.obs.ranges.non_char,
          &ReferenceSeq(self.states.node(node)),
          &self.partition.alphabet,
        );
        #[cfg(test)]
        EXPLICIT_AWAY.with(|count| count.set(count.get() + dropped));
        let _ = dropped;
      });
    });
    #[cfg(test)]
    SATURATED_AWAY.with(|count| count.set(count.get() + before - full.shared.ranged.len()));
  }

  #[expect(clippy::too_many_arguments, reason = "one step transition of the walk")]
  fn step_into(
    &self,
    node: GraphNodeKey,
    frame: &Frame<'_>,
    target: Step,
    outside: SparseSeqDistribution,
    key: &[(usize, AsciiChar, AsciiChar)],
    context: &Context<'_>,
    radius: usize,
    places: &mut Vec<Scored>,
  ) -> Result<(), Report> {
    let (next, back) = self.across(node, target)?;
    // Every message built before the step is keyed through the states of the node the walk reaches.
    let crossed = self.crossed(node, target);
    let next_key = cross_key(key, crossed.iter().copied());
    if context.candidates.scored(target.edge()) && !context.stays.contains(&target.edge()) {
      let near_is_above = matches!(target, Step::Down(..));
      places.push(if context.collect_rows {
        Scored::Rows {
          target: target.edge(),
          rows: with_context("rows", 3, || {
            self.attachment_rows(frame, &outside, target, key, context)
          })?,
          near_is_above,
        }
      } else {
        let info = *context
          .targets
          .get(&target.edge())
          .ok_or_else(|| make_internal_report!("A scored place has no lengths"))?;
        let (near, far) = if near_is_above {
          (info.lengths.above, info.lengths.below)
        } else {
          (info.lengths.below, info.lengths.above)
        };
        Scored::Place(Placement {
          target: target.edge(),
          lengths: info.lengths,
          log_lh: walk_phase("attachment", node.as_usize(), || {
            with_context("attachment", 3, || {
              self.attachment_log_lh(frame, &outside, target, key, context, (near, far, info.lengths.pendant))
            })
          })?,
          #[cfg(test)]
          cost: info.cost,
        })
      });
    }
    let carried = Carried {
      message: outside,
      at: node,
      key: cross_key(&[], crossed),
    };
    self.visit(next, Some(back), Some(&carried), &next_key, context, radius - 1, places)
  }

  /// The log-likelihood of the tree with the subtree attached on the edge of the target, at the lengths from the node,
  /// to the far end and of the pendant edge: the message from the side of the node, the message of the side of the
  /// target, and the message of the subtree, at the new vertex with the prior.
  fn attachment_log_lh(
    &self,
    frame: &Frame<'_>,
    outside: &SparseSeqDistribution,
    target: Step,
    key: &[(usize, AsciiChar, AsciiChar)],
    context: &Context<'_>,
    (near, far, pendant): (f64, f64, f64),
  ) -> Result<LogLh, Report> {
    let outside = Arm {
      message: outside,
      side: FactorSide::Remote {
        key: &[],
        no_data: &[],
        gaps: &self.partition.obs_nodes()[&frame.key].ranges.gaps,
      },
      length: near,
    }
    .propagate(self.partition, self.gtr);
    let beyond_cached = (context.cache.is_some() && far.to_bits() == self.lengths[&target.edge()].to_bits())
      .then(|| self.cached_fitted_arm(target, context.cache).0);
    let beyond_owned;
    let beyond_factor = if let Some(cached) = &beyond_cached {
      VertexFactor::new(cached, self.fitted_side(target))
    } else {
      let mut beyond = self.fitted_arm(target, 1.0);
      beyond.length = far;
      beyond_owned = beyond.propagate(self.partition, self.gtr);
      beyond_owned.factor()
    };
    let pruned_back = &self.backward[&self.pruned];
    let subtree = propagate_message(self.partition, self.gtr, &pruned_back.msg_to_parent, pendant);
    let factors = [
      outside.factor(),
      beyond_factor,
      VertexFactor::new(
        &subtree,
        FactorSide::Remote {
          key,
          no_data: &pruned_back.child_no_data,
          gaps: &self.partition.obs_nodes()[&context.subtree].ranges.gaps,
        },
      ),
    ];
    let vertex = Vertex {
      partition: frame.partition,
      states: frame.states,
      key: frame.key,
      obs: &frame.obs,
      no_data: &[],
      read_through: &[],
    };
    vertex_log_lh_with_sequence(
      &vertex,
      &ReferenceSeq(frame.states.node(frame.key)),
      &factors,
      Some(self.gtr.pi()),
    )
  }

  /// The log-likelihood of the tree as it is, which every move is weighed against: the product at the parent of the
  /// subtree of the messages of all its sides, the subtree included.
  #[cfg(test)]
  pub(crate) fn stay(&self) -> Result<LogLh, Report> {
    let (parent, _) = self.graph.edge_endpoints(self.pruned)?;
    let arms = self
      .steps(parent)?
      .iter()
      .copied()
      .map(|step| self.fitted_arm(step, 1.0))
      .collect::<Vec<_>>();
    vertex_log_lh(&self.frame(parent)?, &arms)
  }

  /// The edges whose places give back the tree as it is, up to lengths, read on the unrooted tree, where a binary root
  /// joins its two edges into one. When the node the subtree hangs from keeps at most two other sides, they form one
  /// edge of the tree without the subtree, and attaching anywhere on it restores the topology; the length fitting of
  /// the stay covers these places. Below a binary root the subtree hangs from the other child, through the edge into
  /// it, which is a stay itself.
  fn stays(&self, cache: Option<&SearchCache>) -> Result<Vec<GraphEdgeKey>, Report> {
    let (parent, _) = self.graph.edge_endpoints(self.pruned)?;
    let (hub, mut stays) = match self.root_partner(parent, self.pruned, cache)? {
      Some((other, edge)) => (other, vec![edge]),
      None => (parent, vec![]),
    };
    let hub_steps = self.steps_cached(hub, cache)?;
    // At a polytomy (degree >= 4) removing one side always leaves >= 3 sides, so no incident edge forms a stay.
    if hub_steps.len() > 3 {
      return Ok(stays);
    }
    let mut sides = vec![];
    for &step in hub_steps.iter() {
      match step {
        Step::Down(_, edge) if edge == self.pruned => {},
        // Below a binary root, the edge up leads back to the subtree.
        Step::Up(_) if hub != parent => {},
        Step::Up(edge) => {
          let (above, _) = self.graph.edge_endpoints(edge)?;
          match self.root_partner(above, edge, cache)? {
            Some((_, other)) => sides.push(vec![edge, other]),
            None => sides.push(vec![edge]),
          }
        },
        Step::Down(_, edge) => sides.push(vec![edge]),
      }
    }
    if sides.len() <= 2 {
      stays.extend(sides.into_iter().flatten());
    }
    Ok(stays)
  }

  /// When `node` is a binary root, the other child than the one below `edge`, with the edge into it.
  fn root_partner(
    &self,
    node: GraphNodeKey,
    edge: GraphEdgeKey,
    cache: Option<&SearchCache>,
  ) -> Result<Option<(GraphNodeKey, GraphEdgeKey)>, Report> {
    let steps = self.steps_cached(node, cache)?;
    if steps.len() != 2 || steps.iter().any(|step| matches!(step, Step::Up(_))) {
      return Ok(None);
    }
    Ok(steps.iter().copied().find_map(|step| match step {
      Step::Down(child, other) if other != edge => Some((child, other)),
      _ => None,
    }))
  }

  /// The rows of the attachment on the edge of the target, before propagation: the message from the side of the node,
  /// the message of the side of the target, and the message of the subtree, in this order.
  fn attachment_rows(
    &self,
    frame: &Frame<'_>,
    outside: &SparseSeqDistribution,
    target: Step,
    key: &[(usize, AsciiChar, AsciiChar)],
    context: &Context<'_>,
  ) -> Result<SiteRows, Report> {
    let pruned_back = &self.backward[&self.pruned];
    let beyond = self.fitted_arm(target, 1.0);
    let factors = [
      VertexFactor::new(
        outside,
        FactorSide::Remote {
          key: &[],
          no_data: &[],
          gaps: &self.partition.obs_nodes()[&frame.key].ranges.gaps,
        },
      ),
      VertexFactor::new(beyond.message, beyond.side),
      VertexFactor::new(
        &pruned_back.msg_to_parent,
        FactorSide::Remote {
          key,
          no_data: &pruned_back.child_no_data,
          gaps: &self.partition.obs_nodes()[&context.subtree].ranges.gaps,
        },
      ),
    ];
    rows_at(frame, &factors)
  }

  /// The node a stay is fitted at, read on the unrooted tree, and its sides, the pruned one first.
  ///
  /// The node is the one the subtree hangs from in the unrooted tree: below a binary root, the other child. A side that
  /// leads through a binary root is the message of the other child of the root, keyed across both edges, along their
  /// summed length, so that where the root sits on its edge changes nothing. Where the other child of a binary root is
  /// a leaf, the stay is fitted at the root: a frame at the leaf would not hold the data of the leaf, which is no side
  /// of it. Both edges of the root are free there, and only their sum counts.
  #[cfg(test)]
  fn stay_sides(&self) -> Result<(GraphNodeKey, Vec<Side>), Report> {
    let (parent, subtree) = self.graph.edge_endpoints(self.pruned)?;
    let partner = self
      .root_partner(parent, self.pruned, None)?
      .filter(|&(other, _)| !self.is_leaf(other));
    let hub = partner.map_or(parent, |(other, _)| other);
    let mut sides = vec![];
    match partner {
      Some((other, edge)) => {
        let key = cross_key(
          &cross_key(&[], up_changes(self.states, subtree)),
          down_changes(self.states, other),
        );
        sides.push(Side::Across {
          remote: subtree,
          edge: self.pruned,
          key,
          edges: vec![self.pruned, edge],
        });
      },
      None => sides.push(Side::Fitted(Step::Down(subtree, self.pruned))),
    }
    for &step in self.steps(hub)?.iter() {
      match step {
        Step::Down(_, edge) if edge == self.pruned => {},
        Step::Up(_) if partner.is_some() => {},
        Step::Up(edge) => {
          let (above, _) = self.graph.edge_endpoints(edge)?;
          match self.root_partner(above, edge, None)? {
            Some((remote, remote_edge)) => {
              let key = cross_key(
                &cross_key(&[], up_changes(self.states, remote)),
                down_changes(self.states, hub),
              );
              sides.push(Side::Across {
                remote,
                edge: remote_edge,
                key,
                edges: vec![edge, remote_edge],
              });
            },
            None => sides.push(Side::Fitted(step)),
          }
        },
        Step::Down(..) => sides.push(Side::Fitted(step)),
      }
    }
    Ok((hub, sides))
  }

  /// The sides a stay fits: the pruned side and, where at most two others remain, those two, which join into one edge
  /// of the tree without the subtree.
  #[cfg(test)]
  fn stay_free(sides: &[Side]) -> Vec<usize> {
    let joined = sides.len() <= 3;
    (0..sides.len()).filter(|&index| index == 0 || joined).collect()
  }

  /// The rows of the stay at its node, before propagation: the free sides, then the fixed ones as one product of the
  /// vertex machinery, so that a polytomy of any degree gives the fit at most one arm more and no product of many rows
  /// underflows.
  #[cfg(test)]
  fn stay_rows(&self, hub: GraphNodeKey, sides: &[Side], free: &[usize]) -> Result<SiteRows, Report> {
    let arms = sides.iter().map(|side| self.side_arm(side)).collect::<Vec<_>>();
    let frame = self.frame(hub)?;
    let fixed = (0..arms.len())
      .filter(|index| !free.contains(index))
      .map(|index| arms[index])
      .collect::<Vec<_>>();
    let combined = if fixed.is_empty() {
      None
    } else {
      Some(outgoing(&frame, &fixed)?)
    };
    let mut factors = free
      .iter()
      .map(|&index| VertexFactor::new(arms[index].message, arms[index].side))
      .collect::<Vec<_>>();
    if let Some(combined) = &combined {
      factors.push(VertexFactor::new(combined, FactorSide::Vertex));
    }
    rows_at(&frame, &factors)
  }

  /// The log-likelihood in this partition of the tree with the sides of the stay at the given lengths.
  #[cfg(test)]
  fn stay_log_lh(&self, hub: GraphNodeKey, sides: &[Side], lengths: &[f64]) -> Result<LogLh, Report> {
    let arms = izip!(sides, lengths)
      .map(|(side, &length)| Arm {
        length,
        ..self.side_arm(side)
      })
      .collect::<Vec<_>>();
    vertex_log_lh(&self.frame(hub)?, &arms)
  }

  /// The shortest length a propagation uses; a shorter one propagates as this.
  #[cfg(test)]
  pub(crate) fn shortest_length(&self) -> f64 {
    fix_branch_length(self.partition.total_length, 0.0)
  }

  #[cfg(test)]
  fn is_leaf(&self, node: GraphNodeKey) -> bool {
    self
      .graph
      .get_node(node)
      .is_some_and(|node| self.graph.children_keys_of(node).next().is_none())
  }

  /// The arm of a side of the node a stay is fitted at.
  #[cfg(test)]
  fn side_arm<'s>(&'s self, side: &'s Side) -> Arm<'s> {
    match side {
      Side::Fitted(step) => self.fitted_arm(*step, 1.0),
      Side::Across {
        remote,
        edge,
        key,
        edges,
      } => Arm {
        message: &self.backward[edge].msg_to_parent,
        side: FactorSide::Remote {
          key,
          no_data: &self.backward[edge].child_no_data,
          gaps: &self.partition.obs_nodes()[remote].ranges.gaps,
        },
        // Each of the two edges propagates at no less than the shortest length, so the arm spans the sum of those.
        length: edges
          .iter()
          .map(|edge| fix_branch_length(self.partition.total_length, self.lengths[edge]))
          .sum(),
      },
    }
  }

  #[cfg(test)]
  fn frame(&self, key: GraphNodeKey) -> Result<Frame<'_>, Report> {
    Frame::new(self.partition, self.states, self.gtr, key)
  }

  fn frame_cached(&self, key: GraphNodeKey, cache: Option<&SearchCache>) -> Result<Frame<'_>, Report> {
    if let Some(cache) = cache {
      if let Some(obs) = cache.frame_obs.borrow().get(key).cloned() {
        return Ok(Frame {
          partition: self.partition,
          states: self.states,
          gtr: self.gtr,
          key,
          obs,
        });
      }
      let obs = Arc::new(collecting_obs(self.partition, self.states, key)?);
      cache.frame_obs.borrow_mut().insert(key, Arc::clone(&obs));
      return Ok(Frame {
        partition: self.partition,
        states: self.states,
        gtr: self.gtr,
        key,
        obs,
      });
    }
    Frame::new(self.partition, self.states, self.gtr, key)
  }

  fn fitted_side(&self, step: Step) -> FactorSide<'_> {
    match step {
      Step::Up(edge) => FactorSide::Parent { edge },
      Step::Down(child, edge) => FactorSide::Child {
        child,
        edge,
        no_data: &self.backward[&edge].child_no_data,
      },
    }
  }

  fn cached_fitted_arm(&self, step: Step, cache: Option<&SearchCache>) -> CachedArm {
    if let Some(cache) = cache {
      let (map, edge) = match step {
        Step::Up(edge) => (&cache.prop_forward, edge),
        Step::Down(_, edge) => (&cache.prop_backward, edge),
      };
      if let Some(cached) = map.borrow().get(edge).cloned() {
        return cached;
      }
      let msg = with_context("walk", 1, || {
        self.fitted_arm(step, 1.0).propagate(self.partition, self.gtr).message
      });
      let spread = divisor_spread(&msg);
      let entry = (Arc::new(msg), spread);
      map.borrow_mut().insert(edge, (Arc::clone(&entry.0), entry.1));
      return entry;
    }
    let msg = with_context("walk", 1, || {
      self.fitted_arm(step, 1.0).propagate(self.partition, self.gtr).message
    });
    let spread = divisor_spread(&msg);
    (Arc::new(msg), spread)
  }

  fn cached_hub_full(
    &self,
    node: GraphNodeKey,
    frame: &Frame<'_>,
    steps: &[Step],
    cache: Option<&SearchCache>,
  ) -> Result<Option<(Arc<SparseSeqDistribution>, SaturationGuard)>, Report> {
    let Some(cache) = cache else {
      return Ok(None);
    };
    if let Some(cached) = cache.hub_full.borrow().get(node) {
      return Ok(cached.as_ref().map(|hub| (Arc::clone(&hub.full), hub.guard)));
    }
    let arms: Vec<(Step, CachedArm)> = steps
      .iter()
      .copied()
      .map(|step| (step, self.cached_fitted_arm(step, Some(cache))))
      .collect();
    let all_divisible = arms
      .iter()
      .all(|(_, (msg, spread))| spread.is_finite() && msg.log_lh.value().is_finite());
    if !all_divisible {
      cache.hub_full.borrow_mut().insert(node, None);
      return Ok(None);
    }
    // Two largest spreads among all fitted arms of `node`, plus one extra max spread to cover
    // a propagated carried arm on visits entering `node` from an adjacent edge.
    let (mut max1, mut max2) = (0.0_f64, 0.0_f64);
    for &(_, (_, spread)) in &arms {
      if spread > max1 {
        max2 = max1;
        max1 = spread;
      } else if spread > max2 {
        max2 = spread;
      }
    }
    let margin = 2.0 * max1 + max2;
    #[cfg(test)]
    let margin = cache.safety_margin_cap.map_or(margin, |cap| margin.min(cap));
    let guard = SaturationGuard::for_divisible(
      self.partition.fold,
      margin,
      clip_saturated(),
      intern_full_products(),
    );
    let factors = arms
      .iter()
      .map(|(step, (msg, _))| VertexFactor::new(msg, self.fitted_side(*step)))
      .collect::<Vec<_>>();
    let mut full_all = walk_phase("full product", node.as_usize(), || {
      with_context("full_product", factors.len(), || {
        product(
          frame,
          &factors,
          None,
          ProfileSpace::LogProbability,
          guard.clip_threshold(),
        )
      })
    })?;
    if let Some(threshold) = guard.fold_threshold() {
      with_context("full_product", 0, || {
        scope("FoldSaturated", full_all.variable.len(), || {
          let _ = fold_saturated_at(
            &mut full_all,
            threshold,
            &frame.obs.ranges.non_char,
            &ReferenceSeq(self.states.node(node)),
            &self.partition.alphabet,
          );
        });
      });
    }
    let arc = Arc::new(full_all);
    cache.hub_full.borrow_mut().insert(
      node,
      Some(CachedHub {
        full: Arc::clone(&arc),
        guard,
      }),
    );
    Ok(Some((arc, guard)))
  }

  fn steps_cached(&self, node: GraphNodeKey, cache: Option<&SearchCache>) -> Result<CachedSteps, Report> {
    if let Some(cache) = cache {
      if let Some(cached) = cache.node_steps.borrow().get(node) {
        return Ok(Arc::clone(cached));
      }
      let steps = node_steps_of(self.graph, node)?;
      cache.node_steps.borrow_mut().insert(node, Arc::clone(&steps));
      return Ok(steps);
    }
    node_steps_of(self.graph, node)
  }

  #[cfg(test)]
  fn steps(&self, node: GraphNodeKey) -> Result<CachedSteps, Report> {
    node_steps_of(self.graph, node)
  }

  /// The message of the side the step leads to, as the fitted tree holds it.
  fn fitted_arm(&self, step: Step, fraction: f64) -> Arm<'_> {
    match step {
      Step::Up(edge) => Arm {
        message: &self.forward[&edge].msg_to_child,
        side: FactorSide::Parent { edge },
        length: self.lengths[&edge] * fraction,
      },
      Step::Down(child, edge) => Arm {
        message: &self.backward[&edge].msg_to_parent,
        side: FactorSide::Child {
          child,
          edge,
          no_data: &self.backward[&edge].child_no_data,
        },
        length: self.lengths[&edge] * fraction,
      },
    }
  }

  /// The carried message, propagated from the node it was built at to the node the walk reached.
  fn carried_arm<'c>(
    &'c self,
    carried: &'c Carried,
    node: GraphNodeKey,
    came_from: Option<Step>,
    fraction: f64,
  ) -> Result<Arm<'c>, Report> {
    let edge = came_from
      .ok_or_else(|| make_internal_report!("A carried message reached node {node} without an edge"))?
      .edge();
    Ok(Arm {
      message: &carried.message,
      side: FactorSide::Remote {
        key: &carried.key,
        no_data: &[],
        gaps: &self.partition.obs_nodes()[&carried.at].ranges.gaps,
      },
      length: self.lengths[&edge] * fraction,
    })
  }
}
