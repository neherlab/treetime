use crate::constants::SUPERTINY_NUMBER;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::{CountSums, MutationCounts, get_branch_mutation_matrix, is_profile_informative};
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::storage::dense::{DenseEdgeBackward, DenseEdgeForward, DenseNodeState};
use eyre::Report;
use ndarray::prelude::*;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;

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
  for edge_key in graph.get_edges().map(|edge| edge.key()) {
    if !inputs.inheritance.carries(edge_key) {
      continue;
    }
    let branch_length = inputs.effective_branch_length(branch_lengths[&edge_key]);
    sums.add_stack(
      &dense_mutation_stack(gtr, branch_length, &backward[&edge_key], &forward[&edge_key]),
      branch_length,
    );
  }
  Ok(sums.finish(dense_root_state(inputs, graph, node_states, n_states)?))
}

pub(crate) fn dense_mutation_stack(
  gtr: &GTR,
  branch_length: f64,
  backward: &DenseEdgeBackward,
  forward: &DenseEdgeForward,
) -> Array3<f64> {
  let exp_qt = gtr.expQt(branch_length) + SUPERTINY_NUMBER;
  get_branch_mutation_matrix(
    &forward.msg_to_child.dis,
    &backward.msg_to_parent.dis,
    &exp_qt,
    &backward.child_no_data,
  )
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
      if treetime_utils::interval::range::range_contains(&root.seq.subtree_no_data, pos) {
        continue;
      }
      if !inputs.filter_uninformative_root || is_profile_informative(row, n_states) {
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
