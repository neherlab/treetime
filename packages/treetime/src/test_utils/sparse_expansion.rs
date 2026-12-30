use crate::branch_lengths::one_mutation;
use crate::cancel::Cancel;
use crate::cancel::NoopCancel;
use crate::constants::MIN_BRANCH_LENGTH_FRACTION;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::shared::data::DenseInputs;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::sequences::fitch_sequence;
use crate::partition::storage::dense::{
  DenseEdgeBackward, DenseEdgeForward, DenseNodeState, DenseSeqDistribution, DenseSeqInfo,
};
use crate::partition::storage::sparse::{NodePosterior, SparseNodeState, SparseSeqDistribution};
use eyre::Report;
use ndarray::{Array2, aview1};
use std::sync::Arc;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{LogLh, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_error;

pub(crate) struct ExpandedEdges {
  pub(crate) backward: EdgeMap<DenseEdgeBackward>,
  pub(crate) forward: EdgeMap<DenseEdgeForward>,
}

pub(crate) fn expanded_dense_inputs(partition: &PartitionMarginalSparse) -> DenseInputs {
  DenseInputs {
    min_branch_length: MIN_BRANCH_LENGTH_FRACTION * one_mutation(partition.total_length),
    filter_uninformative_root: true,
    inheritance: partition.inheritance().clone(),
  }
}

pub(crate) fn expand_sparse_edges(sparse: &SparseReconstruction, graph: &Graph) -> Result<ExpandedEdges, Report> {
  let partition = &sparse.partition;
  let pi = sparse.gtr.pi();
  let length = partition.length;
  let n_states = partition.alphabet.n_canonical();
  let mut expanded = ExpandedEdges {
    backward: EdgeMap::new(),
    forward: EdgeMap::new(),
  };
  let sequences = fitch_node_sequences(partition, &GraphSchedule::new(graph)?, &sparse.node_states, &NoopCancel)?;
  for edge in graph.get_edges() {
    let edge_key = edge.key();
    let parent = &*sequences[&edge.source()];
    let child = &*sequences[&edge.target()];
    let edge_backward = &sparse.edges.backward[&edge_key];
    let msg_to_child = &sparse.edges.forward[&edge_key].msg_to_child;
    let no_data = &edge_backward.child_no_data;
    let mut child_rows = Array2::zeros((length, n_states));
    let mut parent_rows = Array2::zeros((length, n_states));
    for pos in 0..length {
      let child_row = match edge_backward.msg_to_parent.variable.get(pos) {
        Some(site) => site.dis.to_vec(),
        None if range_contains(no_data, pos) => vec![1.0; n_states],
        None => fixed_row(&edge_backward.msg_to_parent, child, pos)?,
      };
      // The dense message towards the child includes the prior.
      let parent_row = match msg_to_child.variable.get(pos) {
        Some(site) => site.dis.to_vec(),
        None => fixed_row(msg_to_child, parent, pos)?,
      };
      let mut parent_row = &aview1(&parent_row) * pi;
      parent_row /= parent_row.sum();
      child_rows.row_mut(pos).assign(&aview1(&child_row));
      parent_rows.row_mut(pos).assign(&parent_row);
    }
    expanded.backward.insert(
      edge_key,
      DenseEdgeBackward {
        child_no_data: no_data.to_vec(),
        msg_to_parent: distribution(child_rows),
        msg_from_child: DenseSeqDistribution::default(),
      },
    );
    expanded.forward.insert(
      edge_key,
      DenseEdgeForward {
        msg_to_child: distribution(parent_rows),
      },
    );
  }
  Ok(expanded)
}

pub(crate) fn expand_sparse_roots(
  sparse: &SparseReconstruction,
  graph: &Graph,
) -> Result<NodeMap<DenseNodeState>, Report> {
  let partition = &sparse.partition;
  let schedule = GraphSchedule::new(graph)?;
  let mut roots = NodeMap::new();
  for root_key in partition.inheritance().roots(&schedule) {
    let root_sequence = fitch_sequence(partition, &schedule, root_key)?;
    let root = sparse.root_posterior(root_key);
    let mut rows = Array2::zeros((partition.length, partition.alphabet.n_canonical()));
    for pos in 0..partition.length {
      rows
        .row_mut(pos)
        .assign(&aview1(&posterior_row(&root, &root_sequence, pos)?));
    }
    roots.insert(
      root_key,
      DenseNodeState {
        seq: DenseSeqInfo {
          subtree_no_data: root.node.no_data.to_vec(),
          ..DenseSeqInfo::default()
        },
        profile: distribution(rows),
      },
    );
  }
  Ok(roots)
}

fn posterior_row(node: &NodePosterior<'_>, sequence: &Seq, pos: usize) -> Result<Vec<f64>, Report> {
  let state = sequence[pos];
  match node.posterior_at(pos, state) {
    Some(posterior) => Ok(posterior.dis.to_vec()),
    None => make_error!("Site {pos} of state '{state}' has no posterior"),
  }
}

fn fixed_row(message: &SparseSeqDistribution, sequence: &Seq, pos: usize) -> Result<Vec<f64>, Report> {
  let state = sequence[pos];
  match message.shared_at(pos, state) {
    Some(fixed) => Ok(fixed.dis.to_vec()),
    None => make_error!("Site {pos} of state '{state}' has no fixed profile"),
  }
}

fn distribution(dis: Array2<f64>) -> DenseSeqDistribution {
  DenseSeqDistribution {
    dis,
    log_lh: LogLh::ZERO,
  }
}

pub(crate) fn fitch_node_sequences(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  node_states: &NodeMap<SparseNodeState>,
  cancel: &dyn Cancel,
) -> Result<NodeMap<Arc<Seq>>, Report> {
  node_states
    .keys()
    .map(|key| {
      cancel.check()?;
      let sequence = fitch_sequence(partition, schedule, key)?;
      let obs = &partition.obs_nodes()[&key];
      let marked =
        crate::partition::marginal::sparse::reconstruct::mark_unknown((*sequence).clone(), obs, &partition.alphabet);
      debug_assert_eq!(
        obs.composition,
        crate::seq::composition::Composition::with_seq(&marked, &partition.alphabet),
        "composition of {key}"
      );
      Ok((key, sequence))
    })
    .collect()
}
