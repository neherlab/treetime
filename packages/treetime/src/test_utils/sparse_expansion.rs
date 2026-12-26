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
use crate::partition::storage::sparse::{SparseNodeState, SparseSeqDistribution};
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
    inheritance: partition.inheritance.clone(),
  }
}

pub(crate) fn expand_sparse_edges(sparse: &SparseReconstruction, graph: &Graph) -> Result<ExpandedEdges, Report> {
  let partition = &sparse.partition;
  let node_states = &sparse.node_states;
  let schedule = GraphSchedule::new(graph)?;
  let length = partition.length;
  let n_states = partition.alphabet.n_canonical();
  let mut expanded = ExpandedEdges {
    backward: EdgeMap::new(),
    forward: EdgeMap::new(),
  };
  let sequences = profile_node_sequences(partition, &schedule, node_states)?;
  for edge in graph.get_edges() {
    let edge_key = edge.key();
    let parent_profile = sparse.posterior(&schedule, edge.source());
    let parent = (&*parent_profile, &*sequences[&edge.source()]);
    let child = (&node_states[&edge.target()], &*sequences[&edge.target()]);
    let edge_backward = &sparse.edges.backward[&edge_key];
    let msg_to_child = &sparse.edges.forward[&edge_key].msg_to_child;
    let no_data = &partition.obs_nodes[&edge.target()].ranges.non_char;
    let mut child_rows = Array2::zeros((length, n_states));
    let mut parent_rows = Array2::zeros((length, n_states));
    for pos in 0..length {
      let child_row = match edge_backward.msg_to_parent.variable.get(pos) {
        Some(site) => site.dis.to_vec(),
        None if range_contains(no_data, pos) => vec![1.0; n_states],
        None => fixed_row(&edge_backward.msg_to_parent, child.1, pos)?,
      };
      let parent_row = match msg_to_child.variable.get(pos) {
        Some(site) => site.dis.to_vec(),
        None if range_contains(no_data, pos) => posterior_row(parent, pos)?,
        None => fixed_row(msg_to_child, parent.1, pos)?,
      };
      child_rows.row_mut(pos).assign(&aview1(&child_row));
      parent_rows.row_mut(pos).assign(&aview1(&parent_row));
    }
    expanded.backward.insert(
      edge_key,
      DenseEdgeBackward {
        excluded: treetime_utils::interval::range_union::range_union(&[no_data.clone(), edge_backward.origins.clone()]),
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
  let sequences = profile_node_sequences(partition, &schedule, &sparse.node_states)?;
  for root_key in sparse.node_states.keys() {
    let origins = match partition.inheritance.parent(&schedule, root_key) {
      None => treetime_utils::interval::range_difference::range_difference(
        &[(0, partition.length)],
        &partition.obs_nodes[&root_key].ranges.non_char,
      ),
      Some((_, parent, _)) => treetime_utils::interval::range_difference::range_difference(
        &partition.obs_nodes[&parent].ranges.non_char,
        &partition.obs_nodes[&root_key].ranges.non_char,
      ),
    };
    if origins.is_empty() {
      continue;
    }
    let root_sequence = &sequences[&root_key];
    let root_profile = sparse.posterior(&schedule, root_key);
    let root = (&*root_profile, &**root_sequence);
    let mut rows = Array2::zeros((partition.length, partition.alphabet.n_canonical()));
    for pos in 0..partition.length {
      rows.row_mut(pos).assign(&aview1(&posterior_row(root, pos)?));
    }
    roots.insert(
      root_key,
      DenseNodeState {
        seq: DenseSeqInfo {
          origins,
          ..DenseSeqInfo::default()
        },
        profile: distribution(rows),
      },
    );
  }
  Ok(roots)
}

fn posterior_row((node, sequence): (&SparseSeqDistribution, &Seq), pos: usize) -> Result<Vec<f64>, Report> {
  let state = sequence[pos];
  match node.profile_at(pos, state) {
    Some(posterior) => Ok(posterior.to_vec()),
    None => make_error!("Site {pos} of state '{state}' has no posterior"),
  }
}

fn fixed_row(message: &SparseSeqDistribution, sequence: &Seq, pos: usize) -> Result<Vec<f64>, Report> {
  let state = sequence[pos];
  match message.fixed_at(pos, state) {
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
      let obs = &partition.obs_nodes[&key];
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

pub(crate) fn profile_node_sequences(
  partition: &PartitionMarginalSparse,
  schedule: &GraphSchedule<'_>,
  node_states: &NodeMap<SparseNodeState>,
) -> Result<NodeMap<Arc<Seq>>, Report> {
  let mut sequences = fitch_node_sequences(partition, schedule, node_states, &NoopCancel)?;
  let alphabet = &partition.alphabet;
  for &key in schedule.postorder() {
    let Some(seq) = sequences.get(key) else { continue };
    let mut updated = (**seq).clone();
    for &(start, end) in &partition.obs_nodes[&key].ranges.non_char {
      for pos in start..end {
        updated[pos] = alphabet
          .canonical()
          .find(|&state| {
            schedule
              .children(key)
              .iter()
              .any(|&(child, _)| sequences.get(child).is_some_and(|s| s[pos] == state))
          })
          .unwrap_or_else(|| {
            if schedule.parents(key).is_empty() {
              partition.root_sequence[pos]
            } else {
              alphabet.unknown()
            }
          });
      }
    }
    sequences.insert(key, Arc::new(updated));
  }
  for &key in schedule.preorder() {
    if let Some((parent, _)) = partition.inheritance.sole_parent(schedule, key)? {
      let source = Arc::clone(&sequences[&parent]);
      let Some(target) = sequences.get_mut(key) else { continue };
      let inherited = Arc::make_mut(target);
      for &(start, end) in &partition.obs_nodes[&key].ranges.non_char {
        for pos in start..end {
          if !alphabet.is_canonical(inherited[pos]) {
            inherited[pos] = source[pos];
          }
        }
      }
    }
  }
  Ok(sequences)
}
