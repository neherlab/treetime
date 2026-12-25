use crate::constants::SUPERTINY_NUMBER;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::{CountSums, MutationCounts, get_branch_mutation_matrix, is_profile_informative};
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::storage::dense::{DenseEdgeBackward, DenseEdgeForward, DenseNodeState};
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::prelude::*;
use rayon::iter::{IntoParallelIterator, IntoParallelRefIterator, ParallelIterator};
use std::collections::BTreeMap;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;

const COUNT_CHUNK_BYTES: usize = 1 << 25;

pub(crate) fn count_transitions_dense(
  inputs: &DenseInputs,
  gtr: &GTR,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  node_states: &NodeMap<DenseNodeState>,
  backward: &EdgeMap<DenseEdgeBackward>,
  forward: &EdgeMap<DenseEdgeForward>,
) -> Result<MutationCounts, Report> {
  let n_states = gtr.pi().len();
  let mut sums = CountSums::new(n_states);
  let edges = graph
    .get_edges()
    .map(|edge| edge.key())
    .filter(|&edge_key| inputs.inheritance.carries(edge_key))
    .map(|edge_key| (edge_key, inputs.effective_branch_length(branch_lengths[&edge_key])))
    .collect_vec();
  let n_sites = backward
    .values()
    .next()
    .map_or(1, |edge| edge.msg_to_parent.dis.nrows());
  let edge_bytes = (n_sites + 1) * n_states * n_states * size_of::<f64>();
  let chunk_len = COUNT_CHUNK_BYTES.div_ceil(edge_bytes.max(1));
  for chunk in edges.chunks(chunk_len) {
    let transitions: BTreeMap<u64, Array2<f64>> = chunk
      .iter()
      .map(|(_, length)| length.to_bits())
      .unique()
      .collect_vec()
      .into_par_iter()
      .map(|bits| (bits, gtr.expQt(f64::from_bits(bits)) + SUPERTINY_NUMBER))
      .collect();
    let stacks = chunk
      .par_iter()
      .map(|(edge_key, length)| {
        let edge = &backward[edge_key];
        get_branch_mutation_matrix(
          &forward[edge_key].msg_to_child.dis,
          &edge.msg_to_parent.dis,
          &transitions[&length.to_bits()],
          &edge.child_no_data,
        )
      })
      .collect::<Vec<_>>();
    for ((_, length), stack) in izip!(chunk, &stacks) {
      sums.add_stack(stack, *length);
    }
  }
  Ok(sums.finish(dense_root_state(inputs, graph, node_states, n_states)?))
}

pub(crate) fn dense_root_state(
  inputs: &DenseInputs,
  graph: &Graph,
  node_states: &NodeMap<DenseNodeState>,
  n_states: usize,
) -> Result<Array1<f64>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let mut root_state = Array1::zeros(n_states);
  for root_key in inputs.inheritance.roots(&schedule) {
    let root = &node_states[&root_key];
    for (pos, row) in root.profile.dis.rows().into_iter().enumerate() {
      if treetime_utils::interval::range::range_contains(&root.seq.root_no_data, pos) {
        continue;
      }
      if !inputs.filter_uninformative_root || is_profile_informative(row, n_states)? {
        if let Some(root_idx) = most_likely_state(&row) {
          root_state[root_idx] += 1.0;
        }
      }
    }
  }
  Ok(root_state)
}

#[derive(Clone, Debug)]
pub struct DenseInputs {
  pub(crate) min_branch_length: f64,
  pub(crate) filter_uninformative_root: bool,
  pub(crate) inheritance: Inheritance,
}

impl DenseInputs {
  pub(crate) fn effective_branch_length(&self, raw: f64) -> f64 {
    raw.max(self.min_branch_length)
  }
}
