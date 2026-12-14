use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::dense::partition::PartitionMarginalDense;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::sparse::{FitchNodeData, SparseEdgeObs, SparseNodeObs, SparseNodeState};
use crate::seq::alignment::NodeSeqInput;
use eyre::Report;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{Seq, seq};

#[derive(Clone, Debug, PartialEq)]
pub struct PartitionFitch {
  pub alphabet: Alphabet,
  pub length: usize,
  pub nodes: NodeMap<FitchNodeData>,
  pub edges: EdgeMap<SparseEdgeObs>,
  pub inheritance: Inheritance,
}

impl PartitionFitch {
  pub fn into_marginal_sparse(
    self,
    graph: &Graph,
  ) -> Result<(PartitionMarginalSparse, NodeMap<SparseNodeState>), Report> {
    let root_key = self.inheritance.root(&GraphSchedule::new(graph)?)?;
    let root_sequence = self.nodes[&root_key].seq.sequence.clone();

    let mut obs_nodes = NodeMap::new();
    let mut node_states = NodeMap::new();
    for (key, node_data) in self.nodes {
      // Only the root keeps its sequence: every other node follows from it and the events of the edges
      let sequence = if key == root_key {
        node_data.seq.sequence
      } else {
        seq![]
      };
      node_states.insert(key, SparseNodeState::new(Arc::new(sequence)));
      obs_nodes.insert(
        key,
        SparseNodeObs {
          unknown: node_data.seq.unknown,
          gaps: node_data.seq.gaps,
          non_char: node_data.seq.non_char,
          composition: node_data.seq.composition,
          fitch: node_data.seq.fitch,
        },
      );
    }

    let partition = PartitionMarginalSparse {
      alphabet: self.alphabet,
      length: self.length,
      total_length: self.length,
      root_sequence,
      obs_nodes,
      obs_edges: self.edges,
      impute_missing_data: false,
      inheritance: self.inheritance,
    };
    Ok((partition, node_states))
  }

  pub(crate) fn into_marginal_dense(
    self,
    graph: &Graph,
    node_inputs: &NodeMap<NodeSeqInput>,
  ) -> Result<PartitionMarginalDense, Report> {
    Ok(PartitionMarginalDense::new(self.alphabet, graph, node_inputs)?.with_inheritance(self.inheritance))
  }

  pub(crate) fn edge_indels(&self, edge_key: GraphEdgeKey) -> Vec<crate::seq::indel::InDel> {
    self.edges[&edge_key].indels.clone()
  }

  pub(crate) fn node_sequence(&self, node_key: GraphNodeKey) -> Seq {
    self.nodes[&node_key].seq.sequence.clone()
  }
}
