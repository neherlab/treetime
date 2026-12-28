//! Likelihood of a subtree attached at a place in the tree other than its own, from the messages of the tree.
//!
//! An attachment splits an edge `a -> b` at a new vertex `x` and hangs the subtree below `x`. The log-likelihood of the
//! resulting tree is the product at `x` of three messages with the prior: the message from the rest of the tree at `a`,
//! propagated to `x`; the message of the subtree of `b`, propagated to `x`; and the message of the attached subtree at
//! its root `s`, propagated along the pendant edge. The product takes the states of `a` as the reference of `x`. The
//! message of `s` keeps the states of `s` as its reference, translated by the key: the positions where the states of
//! `s` and `a` differ.

use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::sparse::forward::unobserved_log_lh;
use crate::partition::marginal::sparse::message::{ProfileSpace, propagate_raw};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::vertex::{FactorSide, Vertex, VertexFactor, vertex_product};
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::{FitchSeqDistribution, SparseNodeObs, SparseSeqDistribution};
use eyre::Report;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection_iter;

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

/// The log-likelihood of the tree whose messages arrive at the vertex: the product of the propagated arms with the
/// prior.
pub(crate) fn vertex_log_lh(frame: &Frame<'_>, arms: &[Arm<'_>]) -> Result<LogLh, Report> {
  let Frame {
    partition,
    states,
    gtr,
    key,
  } = *frame;
  // Where every arm below the vertex lacks data, the vertex has none: the product leaves those ranges out and the
  // message from above carries their likelihood, as the passes do at a node whose subtree has no data.
  let below = arms
    .iter()
    .filter(|arm| !matches!(arm.side, FactorSide::Parent { .. }))
    .map(|arm| match arm.side {
      FactorSide::Child { no_data, .. } | FactorSide::Remote { no_data, .. } => no_data.to_vec(),
      FactorSide::Parent { .. } | FactorSide::Vertex => vec![],
    })
    .collect::<Vec<_>>();
  let no_data: Vec<(usize, usize)> = if below.is_empty() {
    vec![]
  } else {
    range_intersection_iter(below.iter()).collect()
  };
  let from_above = arms.iter().find(|arm| matches!(arm.side, FactorSide::Parent { .. }));
  // Without a message from above, the vertex is the root of the scored tree and no range is left out.
  let no_data = if from_above.is_some() { no_data } else { vec![] };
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
  let obs = collecting_obs(frame, &no_data)?;
  let vertex = Vertex {
    partition,
    states,
    key,
    obs: &obs,
    no_data: &no_data,
  };
  let product = vertex_product(&vertex, &factors, None, Some(gtr.pi()), ProfileSpace::Probability)?;
  let unobserved = match from_above {
    Some(arm) => unobserved_log_lh(arm.message, &no_data, gtr.pi()),
    None => LogLh::ZERO,
  };
  Ok(product.log_lh + unobserved)
}

/// The observation of a vertex that collects every message of the tree: unknown only where no message has data, and
/// on the unknown ranges of the frame node with the reference states that it inherits from its ancestors.
fn collecting_obs(frame: &Frame<'_>, no_data: &[(usize, usize)]) -> Result<SparseNodeObs, Report> {
  let alphabet = &frame.partition.alphabet;
  let own = &frame.partition.obs_nodes[&frame.key];
  let inherited = range_difference(&own.ranges.unknown, no_data);
  let mut composition = own.composition.clone();
  if !inherited.is_empty() {
    let counts = frame
      .states
      .node(frame.key)
      .count_reference_states(alphabet, &inherited, &[]);
    for (state, count) in alphabet.canonical().zip(counts) {
      composition.adjust_count(state, isize::try_from(count)?);
    }
  }
  Ok(SparseNodeObs {
    ranges: ObservationRanges::new(no_data.to_vec(), own.ranges.gaps.clone()),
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
  changes.sort_unstable_by_key(|&(pos, _, _)| pos);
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
  partition.obs_edges[&edge]
    .fitch_subs()
    .iter()
    .map(|sub| (sub.pos(), sub.qry(), sub.reff()))
    .collect()
}
