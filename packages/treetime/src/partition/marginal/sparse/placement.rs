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
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_report;

/// A message arriving at the vertex of an attachment, with its side and the length that separates it from the vertex.
pub(crate) struct Arm<'a> {
  pub(crate) message: &'a SparseSeqDistribution,
  pub(crate) side: FactorSide<'a>,
  pub(crate) length: f64,
}

/// The vertex of an attachment: the node whose states index the product.
pub(crate) struct Frame<'a> {
  pub(crate) partition: &'a PartitionMarginalSparse,
  pub(crate) states: &'a PathStates<'a>,
  pub(crate) gtr: &'a GTR,
  pub(crate) key: GraphNodeKey,
}

/// The product of the arms at the vertex of the frame.
///
/// Nothing is left out: where an arm has no data the product takes it as the identity, so a position that only one
/// side has data at keeps that side's evidence, and a position that no side has data at gives the prior and no
/// likelihood. The rows of the result therefore stand for every position, whichever side the walk later uses them on.
fn product_of_arms(
  frame: &Frame<'_>,
  arms: &[Arm<'_>],
  weight: Option<&Array1<f64>>,
) -> Result<SparseSeqDistribution, Report> {
  let Frame {
    partition,
    states,
    gtr,
    key,
  } = *frame;
  let propagated = arms
    .iter()
    .map(|arm| {
      let length = fix_branch_length(partition.total_length, arm.length);
      propagate_raw(&gtr.expQt(length).t().to_owned(), arm.message)
    })
    .collect::<Vec<_>>();
  let factors = arms
    .iter()
    .zip(&propagated)
    .map(|(arm, message)| VertexFactor::new(message, arm.side))
    .collect::<Vec<_>>();
  let obs = collecting_obs(frame)?;
  let vertex = Vertex {
    partition,
    states,
    key,
    obs: &obs,
    no_data: &[],
  };
  vertex_product_with_sequence(
    &vertex,
    &ReferenceSeq(states.node(key)),
    &factors,
    weight,
    ProfileSpace::Probability,
  )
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
/// product covers the position, the state it inherits from its ancestors stands for it, so that the counts of the
/// product and the composition of the vertex agree.
struct ReferenceSeq<'s, 'a>(PathSeq<'s, 'a>);

impl NodeSeq for ReferenceSeq<'_, '_> {
  fn count_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    self.0.count_reference_states(alphabet, ranges, listed)
  }

  fn count_reference_states(
    &self,
    alphabet: &Alphabet,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    self.0.count_reference_states(alphabet, ranges, listed)
  }

  fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
    self.0.for_each_state(ranges, visit);
  }
}

/// The observation of a vertex that collects the messages of the whole tree: it has a state at every position that
/// the tree has data at, so the positions where the node itself has none count with the state it inherits.
fn collecting_obs(frame: &Frame<'_>) -> Result<SparseNodeObs, Report> {
  let alphabet = &frame.partition.alphabet;
  let own = &frame.partition.obs_nodes[&frame.key];
  let mut composition = own.composition.clone();
  if !own.ranges.unknown.is_empty() {
    for (state, count) in
      alphabet.canonical().zip(
        frame
          .states
          .node(frame.key)
          .count_reference_states(alphabet, &own.ranges.unknown, &[]),
      )
    {
      composition.adjust_count(state, isize::try_from(count)?);
    }
  }
  Ok(SparseNodeObs {
    ranges: ObservationRanges::new(vec![], own.ranges.gaps.clone()),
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

/// The changes of states when crossing an edge from child to parent: `(position, child state, parent state)`.
pub(crate) fn up_changes(
  partition: &PartitionMarginalSparse,
  edge: GraphEdgeKey,
) -> Vec<(usize, AsciiChar, AsciiChar)> {
  edge_changes(partition, edge)
    .map(|(pos, parent, child)| (pos, child, parent))
    .collect()
}

/// The changes of the states when crossing an edge from the parent to the child, as `fn cross_key()` takes them.
pub(crate) fn down_changes(
  partition: &PartitionMarginalSparse,
  edge: GraphEdgeKey,
) -> Vec<(usize, AsciiChar, AsciiChar)> {
  edge_changes(partition, edge).collect()
}

/// Every position where the states of the two ends of an edge differ, as `(position, parent state, child state)`:
/// its substitutions, and the gap an indel leaves at one of its ends, as `PathStates` reads them.
fn edge_changes(
  partition: &PartitionMarginalSparse,
  edge: GraphEdgeKey,
) -> impl Iterator<Item = (usize, AsciiChar, AsciiChar)> + '_ {
  let obs = &partition.obs_edges[&edge];
  let gap = partition.alphabet.gap();
  let subs = obs.fitch_subs().iter().map(|sub| (sub.pos(), sub.reff(), sub.qry()));
  let indels = obs.indels.iter().flat_map(move |indel| {
    (indel.range.0..indel.range.1).map(move |pos| {
      let letter = indel.seq[pos - indel.range.0];
      if indel.is_deletion() {
        (pos, letter, gap)
      } else {
        (pos, gap, letter)
      }
    })
  });
  // An indel takes precedence, as `fn PathStates::edge_event()` gives it.
  indels.chain(subs)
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

/// A place the walk scored: the edge it splits, the log-likelihood of the tree it gives, and the substitutions that
/// attaching the subtree there costs under parsimony.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Placement {
  pub(crate) target: GraphEdgeKey,
  pub(crate) log_lh: LogLh,
  pub(crate) cost: usize,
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
    let Some(best) = costs.iter().map(|(_, cost, _)| *cost).min() else {
      return Ok(vec![]);
    };
    let within = |cost: &usize| *cost <= best.saturating_add(slack);
    let score: BTreeSet<GraphEdgeKey> = costs
      .iter()
      .filter(|(_, cost, _)| within(cost))
      .map(|(edge, _, _)| *edge)
      .collect();
    // The edges of the paths that reach a candidate are crossed, to carry the messages, but not scored.
    let cross: BTreeSet<GraphEdgeKey> = costs
      .iter()
      .filter(|(_, cost, _)| within(cost))
      .flat_map(|(_, _, path)| path.iter().copied())
      .chain(score.iter().copied())
      .collect();
    self.scored(radius, &Candidates::Edges { score, cross })
  }

  /// The parsimony cost of every place in the radius, with the edges of the path the walk took to reach it. It reads
  /// the keys only.
  fn costs(&self, radius: usize) -> Result<Vec<(GraphEdgeKey, usize, Vec<GraphEdgeKey>)>, Report> {
    let (parent, _) = self.graph.edge_endpoints(self.pruned)?;
    let key = cross_key(&[], up_changes(self.partition, self.pruned));
    let mut costs = vec![];
    self.walk_costs(parent, None, &key, &[], radius, &mut costs)?;
    Ok(costs)
  }

  fn walk_costs(
    &self,
    node: GraphNodeKey,
    came_from: Option<Step>,
    key: &[(usize, AsciiChar, AsciiChar)],
    path: &[GraphEdgeKey],
    radius: usize,
    costs: &mut Vec<(GraphEdgeKey, usize, Vec<GraphEdgeKey>)>,
  ) -> Result<(), Report> {
    if radius == 0 {
      return Ok(());
    }
    for target in self.steps(node)? {
      if Some(target) == came_from || target.edge() == self.pruned {
        continue;
      }
      let crossed = self.crossed(target);
      let next_key = cross_key(key, crossed);
      costs.push((
        target.edge(),
        attachment_cost(key, &next_key, &self.backward[&self.pruned].child_no_data),
        path.to_vec(),
      ));
      let (next, back) = self.across(node, target)?;
      let mut path = path.to_vec();
      path.push(target.edge());
      self.walk_costs(next, Some(back), &next_key, &path, radius - 1, costs)?;
    }
    Ok(())
  }

  fn scored(&self, radius: usize, candidates: &Candidates) -> Result<Vec<Placement>, Report> {
    let (parent, subtree) = self.graph.edge_endpoints(self.pruned)?;
    let key = cross_key(&[], up_changes(self.partition, self.pruned));
    let pendant = self.lengths[&self.pruned];
    let mut places = vec![];
    self.visit(
      parent,
      None,
      None,
      &key,
      subtree,
      pendant,
      radius,
      candidates,
      &mut places,
    )?;
    Ok(places)
  }

  /// The states of the node the walk leaves, read through the states of the one the step reaches.
  fn crossed(&self, step: Step) -> Vec<(usize, AsciiChar, AsciiChar)> {
    match step {
      Step::Up(edge) => up_changes(self.partition, edge),
      Step::Down(_, edge) => down_changes(self.partition, edge),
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
  #[expect(clippy::too_many_arguments, reason = "one frame of the walk")]
  fn visit(
    &self,
    node: GraphNodeKey,
    came_from: Option<Step>,
    carried: Option<&Carried>,
    key: &[(usize, AsciiChar, AsciiChar)],
    subtree: GraphNodeKey,
    pendant: f64,
    radius: usize,
    candidates: &Candidates,
    places: &mut Vec<Placement>,
  ) -> Result<(), Report> {
    if radius == 0 {
      return Ok(());
    }
    let steps = self.steps(node)?;
    for &target in &steps {
      if Some(target) == came_from || target.edge() == self.pruned || !candidates.crossed(target.edge()) {
        continue;
      }
      let half = self.lengths[&target.edge()] / 2.0;
      let outside = {
        let mut arms = vec![];
        if let Some(carried) = carried {
          arms.push(self.carried_arm(carried, node, came_from, 1.0)?);
        }
        for &step in &steps {
          if step == target || Some(step) == came_from || step.edge() == self.pruned {
            continue;
          }
          arms.push(self.fitted_arm(step, 1.0));
        }
        outgoing(&self.frame(node), &arms)?
      };
      let pruned_back = &self.backward[&self.pruned];
      let arms_key = key;
      let arms = vec![
        Arm {
          message: &outside,
          side: FactorSide::Remote {
            key: &[],
            no_data: &[],
            gaps: &self.partition.obs_nodes[&node].ranges.gaps,
          },
          length: half,
        },
        self.fitted_arm(target, 0.5),
        Arm {
          message: &pruned_back.msg_to_parent,
          side: FactorSide::Remote {
            key,
            no_data: &pruned_back.child_no_data,
            gaps: &self.partition.obs_nodes[&subtree].ranges.gaps,
          },
          length: pendant,
        },
      ];
      let log_lh = if candidates.scored(target.edge()) {
        Some(vertex_log_lh(&self.frame(node), &arms)?)
      } else {
        None
      };
      drop(arms);
      let (next, back) = self.across(node, target)?;
      // Every message built before the step is keyed through the states of the node the walk reaches.
      let crossed = self.crossed(target);
      let carried = Carried {
        message: outside,
        at: node,
        key: cross_key(&[], crossed.iter().copied()),
      };
      let key = cross_key(key, crossed);
      if let Some(log_lh) = log_lh {
        places.push(Placement {
          target: target.edge(),
          log_lh,
          cost: attachment_cost(arms_key, &key, &self.backward[&self.pruned].child_no_data),
        });
      }
      self.visit(
        next,
        Some(back),
        Some(&carried),
        &key,
        subtree,
        pendant,
        radius - 1,
        candidates,
        places,
      )?;
    }
    Ok(())
  }

  fn frame(&self, key: GraphNodeKey) -> Frame<'_> {
    Frame {
      partition: self.partition,
      states: self.states,
      gtr: self.gtr,
      key,
    }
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
