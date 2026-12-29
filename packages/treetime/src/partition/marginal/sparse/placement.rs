//! Likelihood of a subtree attached at a place in the tree other than its own, from the messages of the tree.
//!
//! An attachment splits an edge `a -> b` at a new vertex `x` and hangs the subtree below `x`. The log-likelihood of the
//! resulting tree is the product at `x` of three messages with the prior: the message from the rest of the tree at `a`,
//! propagated to `x`; the message of the subtree of `b`, propagated to `x`; and the message of the attached subtree at
//! its root `s`, propagated along the pendant edge. The product takes the states of `a` as the reference of `x`. The
//! message of `s` keeps the states of `s` as its reference, translated by the key: the positions where the states of
//! `s` and `a` differ.

use crate::alphabet::alphabet::Alphabet;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::sparse::forward::DIVISION_FROM;
use crate::partition::marginal::sparse::message::{ProfileSpace, propagate_raw};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::marginal::sparse::path_states::PathSeq;
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::vertex::{FactorSide, Vertex, VertexFactor, vertex_product_with_sequence};
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::INLINE_STATES;
use crate::partition::storage::sparse::{FitchSeqDistribution, SparseNodeObs, SparseSeqDistribution};
use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward};
use eyre::Report;
use ndarray::Array1;
use smallvec::SmallVec;
use std::cmp::Ordering;
use std::collections::BTreeSet;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::make_internal_report;

/// A message arriving at the vertex of an attachment, with its side and the length that separates it from the vertex.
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
  pub(crate) gtr: &'a GTR,
  pub(crate) key: GraphNodeKey,
  obs: SparseNodeObs,
}

impl<'a> Frame<'a> {
  pub(crate) fn new(
    partition: &'a PartitionMarginalSparse,
    states: &'a PathStates<'a>,
    gtr: &'a GTR,
    key: GraphNodeKey,
  ) -> Result<Self, Report> {
    let obs = collecting_obs(partition, states, key)?;
    Ok(Self {
      partition,
      states,
      gtr,
      key,
      obs,
    })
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
) -> Result<SparseSeqDistribution, Report> {
  let vertex = Vertex {
    partition: frame.partition,
    states: frame.states,
    key: frame.key,
    obs: &frame.obs,
    no_data: &[],
  };
  vertex_product_with_sequence(
    &vertex,
    &ReferenceSeq(frame.states.node(frame.key)),
    factors,
    weight,
    space,
  )
}

/// The product of the arms at the vertex of the frame, each propagated to it.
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
  product(frame, &factors, weight, ProfileSpace::Probability)
}

/// The log-likelihood of the tree whose messages arrive at the vertex: the product of the propagated arms with the
/// prior.
pub(crate) fn vertex_log_lh(frame: &Frame<'_>, arms: &[Arm<'_>]) -> Result<LogLh, Report> {
  Ok(product_of_arms(frame, arms, Some(frame.gtr.pi()))?.log_lh)
}

/// The message at the vertex of the frame of everything its arms describe, without the prior.
pub(crate) fn outgoing(frame: &Frame<'_>, arms: &[Arm<'_>]) -> Result<SparseSeqDistribution, Report> {
  product_of_arms(frame, arms, None)
}

/// The states of a node as a vertex of a placement reads them: where the node has no state of its own but the
/// product covers the position, the state it inherits stands for it, read through deletions, so that the counts of the
/// product and the composition of the vertex agree, and a deleted range counts by the states that index the rows of the
/// messages there.
struct ReferenceSeq<'s, 'a>(PathSeq<'s, 'a>);

impl NodeSeq for ReferenceSeq<'_, '_> {
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    self.count_reference_states(alphabet, ranges, listed)
  }

  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    self.0.count_ancestral_states(alphabet, ranges, listed)
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    self.0.for_each_ancestral_state(ranges, visit);
  }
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
  let alphabet = &partition.alphabet;
  let own = &partition.obs_nodes[&key];
  let mut composition = own.composition.clone();
  let (gained, inherited) = if own.ranges.non_char.is_empty() {
    (vec![], vec![])
  } else {
    let node = states.node(key);
    let gained = node.ancestral_gaps(&own.ranges.non_char);
    let inherited = range_difference(&own.ranges.non_char, &gained);
    (gained, inherited)
  };
  if !inherited.is_empty() {
    for (state, count) in alphabet
      .canonical()
      .zip(states.node(key).count_ancestral_states(alphabet, &inherited, &[]))
    {
      composition.adjust_count(state, isize::try_from(count)?);
    }
  }
  Ok(SparseNodeObs {
    ranges: ObservationRanges::new(vec![], gained),
    composition,
    fitch: FitchSeqDistribution::default(),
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
    .into_iter()
    .map(|(pos, parent, child)| (pos, child, parent))
    .collect()
}

/// The changes of the states when crossing the edge into `child` from the parent to the child, as `fn cross_key()`
/// takes them.
pub(crate) fn down_changes(states: &PathStates<'_>, child: GraphNodeKey) -> Vec<(usize, AsciiChar, AsciiChar)> {
  states.edge_changes(child)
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
pub(crate) struct ParsimonySplit {
  near_only: usize,
  far_only: usize,
  changes: usize,
  cost: usize,
}

impl ParsimonySplit {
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

/// The parsimony cost of attaching the subtree on an edge: the positions where it differs from both ends of the edge,
/// each of which costs one substitution wherever the attachment splits the edge. The keys of the two ends list the
/// positions where the subtree differs from that end, so the cost is the positions both of them list. Positions the
/// subtree has no data at cost nothing.
fn attachment_cost(
  near: &[(usize, AsciiChar, AsciiChar)],
  far: &[(usize, AsciiChar, AsciiChar)],
  no_data: &[(usize, usize)],
) -> usize {
  let (mut i, mut j, mut cost) = (0, 0, 0);
  while i < near.len() && j < far.len() {
    match near[i].0.cmp(&far[j].0) {
      Ordering::Less => i += 1,
      Ordering::Greater => j += 1,
      Ordering::Equal => {
        if !range_contains(no_data, near[i].0) {
          cost += 1;
        }
        i += 1;
        j += 1;
      },
    }
  }
  cost
}

/// The edges the walk is asked for, so that it builds no message it does not need.
enum Candidates {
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
      Self::All => true,
      Self::Edges { cross, .. } => cross.contains(&edge),
    }
  }

  fn scored(&self, edge: GraphEdgeKey) -> bool {
    match self {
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

/// The parsimony cost of a place, as the first pass of the filter finds it.
struct PlaceCost {
  edge: GraphEdgeKey,
  cost: usize,
  /// The index, among the costs, of the place whose edge the walk crossed to reach this one; none next to the subtree.
  before: Option<usize>,
}

/// What stays the same over a walk.
struct Context<'a> {
  /// The root of the pruned subtree.
  subtree: GraphNodeKey,
  /// The positions the subtree has data at, which the pendant length is a fraction of.
  sites_with_data: usize,
  candidates: &'a Candidates,
  /// The edges whose places give back the tree as it is, which are not scored.
  stays: &'a [GraphEdgeKey],
  /// The number of arms besides the subtree from which a node divides each target out of one product.
  division_from: usize,
}

impl Walk<'_> {
  /// The places within `radius` edges of the place the subtree was pruned from, each scored at the middle of the edge
  /// it splits, with the pendant length of the pruned edge.
  pub(crate) fn scores(&self, radius: usize) -> Result<Vec<Placement>, Report> {
    self.scored(radius, &Candidates::All)
  }

  /// The same, scoring only the places whose parsimony cost is within `slack` of the cheapest place in the radius,
  /// and carrying messages only along the paths that reach one.
  ///
  /// The cost of a place is read from the keys alone, so the first pass touches no message. Parsimony is not
  /// monotonic along the tree: a cheap place can lie behind an expensive one, so the first pass covers the whole
  /// radius before the second scores anything.
  pub(crate) fn scores_within_slack(&self, radius: usize, slack: usize) -> Result<Vec<Placement>, Report> {
    let costs = self.costs(radius)?;
    let stays = self.stays()?;
    let moves = || costs.iter().filter(|place| !stays.contains(&place.edge));
    let Some(best) = moves().map(|place| place.cost).min() else {
      return Ok(vec![]);
    };
    let mut score = BTreeSet::new();
    let mut cross = BTreeSet::new();
    for place in moves().filter(|place| place.cost <= best.saturating_add(slack)) {
      score.insert(place.edge);
      // The edges of the path that reaches a candidate are crossed, to carry the messages, but not scored. Paths share
      // their beginnings, so the climb stops at the first edge already marked.
      let mut next = Some(place);
      while let Some(on_path) = next {
        if !cross.insert(on_path.edge) {
          break;
        }
        next = on_path.before.map(|index| &costs[index]);
      }
    }
    self.scored(radius, &Candidates::Edges { score, cross })
  }

  /// The parsimony cost of every place in the radius, each with the place the walk crossed to reach its edge. It reads
  /// the keys only.
  fn costs(&self, radius: usize) -> Result<Vec<PlaceCost>, Report> {
    let (parent, subtree) = self.graph.edge_endpoints(self.pruned)?;
    let key = cross_key(&[], up_changes(self.states, subtree));
    let mut costs = vec![];
    self.walk_costs(parent, None, &key, None, radius, &mut costs)?;
    Ok(costs)
  }

  fn walk_costs(
    &self,
    node: GraphNodeKey,
    came_from: Option<Step>,
    key: &[(usize, AsciiChar, AsciiChar)],
    before: Option<usize>,
    radius: usize,
    costs: &mut Vec<PlaceCost>,
  ) -> Result<(), Report> {
    if radius == 0 {
      return Ok(());
    }
    for target in self.steps(node)? {
      if Some(target) == came_from || target.edge() == self.pruned {
        continue;
      }
      let crossed = self.crossed(node, target);
      let next_key = cross_key(key, crossed);
      let index = costs.len();
      costs.push(PlaceCost {
        edge: target.edge(),
        cost: attachment_cost(key, &next_key, &self.backward[&self.pruned].child_no_data),
        before,
      });
      let (next, back) = self.across(node, target)?;
      self.walk_costs(next, Some(back), &next_key, Some(index), radius - 1, costs)?;
    }
    Ok(())
  }

  fn scored(&self, radius: usize, candidates: &Candidates) -> Result<Vec<Placement>, Report> {
    self.scored_dividing_from(radius, candidates, DIVISION_FROM)
  }

  /// The places within the radius, as `fn scores()` gives them, dividing at every node with at least `division_from`
  /// arms besides the subtree: `0` divides wherever it can, `usize::MAX` never does.
  #[cfg(test)]
  pub(crate) fn scores_dividing_from(&self, radius: usize, division_from: usize) -> Result<Vec<Placement>, Report> {
    self.scored_dividing_from(radius, &Candidates::All, division_from)
  }

  fn scored_dividing_from(
    &self,
    radius: usize,
    candidates: &Candidates,
    division_from: usize,
  ) -> Result<Vec<Placement>, Report> {
    let (parent, subtree) = self.graph.edge_endpoints(self.pruned)?;
    let key = cross_key(&[], up_changes(self.states, subtree));
    let no_data = &self.backward[&self.pruned].child_no_data;
    let context = Context {
      subtree,
      sites_with_data: self
        .partition
        .length
        .saturating_sub(no_data.iter().map(|(start, end)| end - start).sum()),
      candidates,
      stays: &self.stays()?,
      division_from,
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
  /// The message towards each of those edges is the product of the messages of every other side of the node. Each
  /// message is propagated to the node once. With at least `division_from` of them besides the subtree, their product
  /// is taken once in log space and each target divides its own message out of it, as `msg_to_child` does at
  /// polytomies, so that a node of degree `d` costs `O(d)` products instead of `O(d²)`.
  #[expect(clippy::too_many_arguments, reason = "one frame of the walk")]
  fn visit(
    &self,
    node: GraphNodeKey,
    came_from: Option<Step>,
    carried: Option<&Carried>,
    key: &[(usize, AsciiChar, AsciiChar)],
    context: &Context<'_>,
    radius: usize,
    places: &mut Vec<Placement>,
  ) -> Result<(), Report> {
    if radius == 0 {
      return Ok(());
    }
    let steps = self.steps(node)?;
    let is_target =
      |step: Step| Some(step) != came_from && step.edge() != self.pruned && context.candidates.crossed(step.edge());
    if !steps.iter().copied().any(is_target) {
      return Ok(());
    }
    let frame = self.frame(node)?;
    // Every side of the node but the subtree: the side the walk came from, whose message it carries, and the sides
    // that the fitted tree describes.
    let mut arms: Vec<(Option<Step>, Propagated<'_>)> = vec![];
    if let Some(carried) = carried {
      arms.push((
        None,
        self
          .carried_arm(carried, node, came_from, 1.0)?
          .propagate(self.partition, self.gtr),
      ));
    }
    for &step in &steps {
      if Some(step) != came_from && step.edge() != self.pruned {
        arms.push((
          Some(step),
          self.fitted_arm(step, 1.0).propagate(self.partition, self.gtr),
        ));
      }
    }
    let n_targets = steps.iter().copied().filter(|&step| is_target(step)).count();
    let full = if n_targets > 1 && arms.len() >= context.division_from {
      let factors = arms.iter().map(|(_, arm)| arm.factor()).collect::<Vec<_>>();
      // In log space, no state underflows, so that dividing out any one side is exact.
      Some(product(&frame, &factors, None, ProfileSpace::LogProbability)?)
    } else {
      None
    };
    for (position, target) in arms
      .iter()
      .enumerate()
      .filter_map(|(position, (step, _))| step.filter(|&step| is_target(step)).map(|step| (position, step)))
    {
      let outside = if let Some(full) = &full {
        let factors = [
          VertexFactor::new(full, FactorSide::Vertex).in_log_space(),
          arms[position].1.factor().divided(),
        ];
        product(&frame, &factors, None, ProfileSpace::Probability)?
      } else {
        let factors = arms
          .iter()
          .enumerate()
          .filter(|&(other, _)| other != position)
          .map(|(_, (_, arm))| arm.factor())
          .collect::<Vec<_>>();
        product(&frame, &factors, None, ProfileSpace::Probability)?
      };
      let (next, back) = self.across(node, target)?;
      // Every message built before the step is keyed through the states of the node the walk reaches.
      let crossed = self.crossed(node, target);
      let n_changes = crossed.len();
      let next_key = cross_key(key, crossed.iter().copied());
      if context.candidates.scored(target.edge()) && !context.stays.contains(&target.edge()) {
        let no_data = &self.backward[&self.pruned].child_no_data;
        let split = ParsimonySplit::new(key, &next_key, n_changes, no_data);
        let (near, far, pendant) = split.lengths(
          self.lengths[&target.edge()],
          self.lengths[&self.pruned],
          context.sites_with_data,
        );
        let log_lh = self.attachment_log_lh(&frame, &outside, target, key, context, (near, far, pendant))?;
        let (above, below) = match target {
          Step::Down(..) => (near, far),
          Step::Up(_) => (far, near),
        };
        places.push(Placement {
          target: target.edge(),
          lengths: Lengths { above, below, pendant },
          log_lh,
          cost: split.cost,
        });
      }
      let carried = Carried {
        message: outside,
        at: node,
        key: cross_key(&[], crossed),
      };
      self.visit(next, Some(back), Some(&carried), &next_key, context, radius - 1, places)?;
    }
    Ok(())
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
        gaps: &self.partition.obs_nodes[&frame.key].ranges.gaps,
      },
      length: near,
    }
    .propagate(self.partition, self.gtr);
    let mut beyond = self.fitted_arm(target, 1.0);
    beyond.length = far;
    let beyond = beyond.propagate(self.partition, self.gtr);
    let pruned_back = &self.backward[&self.pruned];
    let subtree = propagate_message(self.partition, self.gtr, &pruned_back.msg_to_parent, pendant);
    let factors = [
      outside.factor(),
      beyond.factor(),
      VertexFactor::new(
        &subtree,
        FactorSide::Remote {
          key,
          no_data: &pruned_back.child_no_data,
          gaps: &self.partition.obs_nodes[&context.subtree].ranges.gaps,
        },
      ),
    ];
    Ok(product(frame, &factors, Some(self.gtr.pi()), ProfileSpace::Probability)?.log_lh)
  }

  /// The log-likelihood of the tree as it is, which every move is weighed against: the product at the parent of the
  /// subtree of the messages of all its sides, the subtree included.
  pub(crate) fn stay(&self) -> Result<LogLh, Report> {
    let (parent, _) = self.graph.edge_endpoints(self.pruned)?;
    let arms = self
      .steps(parent)?
      .into_iter()
      .map(|step| self.fitted_arm(step, 1.0))
      .collect::<Vec<_>>();
    vertex_log_lh(&self.frame(parent)?, &arms)
  }

  /// The edges whose places give back the tree as it is, up to lengths, read on the unrooted tree, where a binary root
  /// joins its two edges into one. When the node the subtree hangs from keeps at most two other sides, they form one
  /// edge of the tree without the subtree, and attaching anywhere on it restores the topology; the length fitting of
  /// the stay covers these places. Below a binary root the subtree hangs from the other child, through the edge into
  /// it, which is a stay itself.
  fn stays(&self) -> Result<Vec<GraphEdgeKey>, Report> {
    let (parent, _) = self.graph.edge_endpoints(self.pruned)?;
    let (hub, mut stays) = match self.root_partner(parent, self.pruned)? {
      Some((other, edge)) => (other, vec![edge]),
      None => (parent, vec![]),
    };
    let mut sides = vec![];
    for step in self.steps(hub)? {
      match step {
        Step::Down(_, edge) if edge == self.pruned => {},
        // Below a binary root, the edge up leads back to the subtree.
        Step::Up(_) if hub != parent => {},
        Step::Up(edge) => {
          let (above, _) = self.graph.edge_endpoints(edge)?;
          match self.root_partner(above, edge)? {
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
  ) -> Result<Option<(GraphNodeKey, GraphEdgeKey)>, Report> {
    let steps = self.steps(node)?;
    if steps.len() != 2 || steps.iter().any(|step| matches!(step, Step::Up(_))) {
      return Ok(None);
    }
    Ok(steps.into_iter().find_map(|step| match step {
      Step::Down(child, other) if other != edge => Some((child, other)),
      _ => None,
    }))
  }

  fn frame(&self, key: GraphNodeKey) -> Result<Frame<'_>, Report> {
    Frame::new(self.partition, self.states, self.gtr, key)
  }

  fn steps(&self, node: GraphNodeKey) -> Result<Vec<Step>, Report> {
    let mut steps = vec![];
    if let Some((_, edge)) = self.graph.node_parent(node)? {
      steps.push(Step::Up(edge));
    }
    let node = self
      .graph
      .get_node(node)
      .ok_or_else(|| make_internal_report!("Node {node} is not in the graph"))?;
    steps.extend(
      self
        .graph
        .children_keys_of(node)
        .map(|(child, edge)| Step::Down(child, edge)),
    );
    Ok(steps)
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
        gaps: &self.partition.obs_nodes[&carried.at].ranges.gaps,
      },
      length: self.lengths[&edge] * fraction,
    })
  }
}
