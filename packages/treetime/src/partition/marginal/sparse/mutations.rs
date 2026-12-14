use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::sample::{Resolve, resolve_profile};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::reconstruct::{LeafDown, LeafDowns, impute_state};
use crate::partition::marginal::sparse::sequences::fitch_sequence;
use crate::partition::storage::sparse::{SparseNodeObs, SparseNodeState};
use crate::seq::mutation::{Mutation, MutationTrack, Sub, combine_edge_mutations};
use crate::{make_internal_error, make_internal_report};
use eyre::Report;
use itertools::{Either, Itertools};
use ndarray::aview1;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use std::iter;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, Seq};

const COMPARED_BLOCK_LEN: usize = 64;

pub(crate) fn sparse_edge_mutations(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  node_states: &NodeMap<SparseNodeState>,
  downs: LeafDowns<'_>,
  impute: bool,
  report_unknown: bool,
  track: &MutationTrack,
) -> Result<EdgeMap<Vec<Mutation>>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = &partition.inheritance;
  inheritance.require_one_parent(&schedule)?;
  let edges = schedule
    .preorder()
    .iter()
    .filter_map(|&key| {
      inheritance
        .parent(&schedule, key)
        .map(|(_, parent_key, edge_key)| (key, (parent_key, edge_key)))
    })
    .collect_vec();
  edges
    .into_par_iter()
    .map(|(child_key, (parent_key, edge_key))| {
      let parent = FitchNode {
        state: &node_states[&parent_key],
        sequence: fitch_sequence(partition, &schedule, node_states, parent_key)?,
      };
      let child_sequence = fitch_sequence(partition, &schedule, node_states, child_key)?;
      let child = EdgeChild::new(
        partition,
        graph,
        (node_states, &child_sequence),
        downs,
        impute,
        child_key,
        (parent_key, &parent.sequence),
        edge_key,
      )?;
      let skip_unknown = !report_unknown && child.leaf.is_some();
      let subs = edge_sequence_subs(&parent, &child, &partition.alphabet, skip_unknown)?;
      let mutations = combine_edge_mutations(subs, &partition.obs_edges[&edge_key].indels, track)?;
      Ok((edge_key, mutations))
    })
    .collect()
}

/// The state of a node and its Fitch sequence
struct FitchNode<'a> {
  state: &'a SparseNodeState,
  sequence: Arc<Seq>,
}

fn edge_sequence_subs(
  parent: &FitchNode<'_>,
  child: &EdgeChild<'_>,
  alphabet: &Alphabet,
  skip_unknown: bool,
) -> Result<Vec<Sub>, Report> {
  if parent.sequence.len() != child.sequence.len() {
    return make_internal_error!(
      "Parent sequence has length {}, but child sequence has length {}",
      parent.sequence.len(),
      child.sequence.len()
    );
  }
  let child_overrides = match &child.leaf {
    Some(_) => Either::Left(
      child
        .obs
        .fitch
        .variable
        .keys()
        .copied()
        .merge(child.obs.unknown.iter().flat_map(|&(start, end)| start..end)),
    ),
    None => Either::Right(posterior_sites(child.state)),
  };
  differing_positions(&parent.sequence, child.sequence)
    .merge(posterior_sites(parent.state))
    .merge(child_overrides)
    .dedup()
    .filter_map(|pos| {
      let qry = child.state_at(pos, alphabet);
      if alphabet.is_gap(qry) || (skip_unknown && qry == alphabet.unknown()) {
        return None;
      }
      let reff = internal_state(parent.state, &parent.sequence, pos, alphabet);
      (reff != qry && !alphabet.is_gap(reff)).then(|| Sub::new(reff, pos, qry))
    })
    .collect()
}

pub(crate) fn differing_positions<'a>(parent: &'a Arc<Seq>, child: &'a Arc<Seq>) -> impl Iterator<Item = usize> + 'a {
  if Arc::ptr_eq(parent, child) {
    return Either::Left(iter::empty());
  }
  let positions = parent
    .as_str()
    .as_bytes()
    .chunks(COMPARED_BLOCK_LEN)
    .zip(child.as_str().as_bytes().chunks(COMPARED_BLOCK_LEN))
    .enumerate()
    .filter(|(_, (parent, child))| parent != child)
    .flat_map(|(block, (parent, child))| {
      parent
        .iter()
        .zip(child.iter())
        .positions(|(parent, child)| parent != child)
        .map(move |offset| block * COMPARED_BLOCK_LEN + offset)
    });
  Either::Right(positions)
}

struct EdgeChild<'a> {
  state: &'a SparseNodeState,
  sequence: &'a Arc<Seq>,
  obs: &'a SparseNodeObs,
  leaf: Option<LeafImputation<'a>>,
}

impl<'a> EdgeChild<'a> {
  #[expect(
    clippy::too_many_arguments,
    reason = "the child of an edge is located by its graph, its partition and its pass results"
  )]
  fn new(
    partition: &'a PartitionMarginalSparse,
    graph: &Graph,
    (node_states, sequence): (&'a NodeMap<SparseNodeState>, &'a Arc<Seq>),
    downs: LeafDowns<'a>,
    impute: bool,
    child_key: GraphNodeKey,
    (parent_key, parent_sequence): (GraphNodeKey, &'a Seq),
    edge_key: GraphEdgeKey,
  ) -> Result<Self, Report> {
    let is_leaf = graph
      .get_node(child_key)
      .ok_or_else(|| make_internal_report!("Node {child_key} not found while deriving its mutations"))?
      .is_leaf();
    let leaf = is_leaf.then(|| LeafImputation {
      impute: impute.then(|| downs.down((edge_key, child_key), parent_key, parent_sequence)),
    });
    Ok(Self {
      state: &node_states[&child_key],
      sequence,
      obs: &partition.obs_nodes[&child_key],
      leaf,
    })
  }

  fn state_at(&self, pos: usize, alphabet: &Alphabet) -> AsciiChar {
    match &self.leaf {
      None => internal_state(self.state, self.sequence, pos, alphabet),
      Some(leaf) => leaf.state_at(self.sequence, self.obs, pos, alphabet),
    }
  }
}

/// The sites where a node has a posterior of its own, other than those without data anywhere: its listed sites and the
/// sites where its subtree has no data, in order
fn posterior_sites(node: &SparseNodeState) -> impl Iterator<Item = usize> + '_ {
  let outside = node.outside.sorted_ranges().flat_map(|(start, end, _)| start..end);
  node.profile.variable.keys().copied().merge(outside)
}

fn internal_state(node: &SparseNodeState, sequence: &Seq, pos: usize, alphabet: &Alphabet) -> AsciiChar {
  let state = sequence[pos];
  if state == alphabet.gap() {
    return state;
  }
  let most_likely = |dis: &[f64]| alphabet.char(resolve_profile(aview1(dis), &mut Resolve::Argmax));
  match node.profile.variable.get(pos) {
    Some(var) => most_likely(var.dis),
    None => node.outside_at(pos, state).map_or_else(
      || node.globally_missing.most_likely_state_at(pos).unwrap_or(state),
      most_likely,
    ),
  }
}

struct LeafImputation<'a> {
  impute: Option<LeafDown<'a>>,
}

impl LeafImputation<'_> {
  fn state_at(&self, sequence: &Seq, node_obs: &SparseNodeObs, pos: usize, alphabet: &Alphabet) -> AsciiChar {
    let ambiguous = node_obs.fitch.variable.get(&pos);
    let state = ambiguous.map_or(sequence[pos], |states| alphabet.set_to_char(*states));
    let Some(down) = &self.impute else {
      return state;
    };
    let visits = usize::from(sorted_ranges_contain(&node_obs.unknown, pos)) + usize::from(ambiguous.is_some());
    (0..visits).fold(state, |state, _| impute_state(state, pos, down, alphabet))
  }
}

fn sorted_ranges_contain(ranges: &[(usize, usize)], pos: usize) -> bool {
  let index = ranges.partition_point(|&(_, end)| end <= pos);
  ranges.get(index).is_some_and(|&(start, _)| start <= pos)
}
