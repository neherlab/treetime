use crate::partition::storage::sparse::SparseEdgeObs;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;

use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;

pub(crate) fn unchanged_edges(graph: &Graph) -> EdgeMap<SparseEdgeObs> {
  graph
    .get_edges()
    .map(|edge| (edge.key(), SparseEdgeObs::default()))
    .collect()
}

pub(crate) fn fitch_edge_obs(subs: Vec<Sub>) -> SparseEdgeObs {
  SparseEdgeObs::new(subs, vec![])
}

pub(crate) fn sparse_edge_obs(subs: Vec<Sub>, indels: Vec<InDel>) -> SparseEdgeObs {
  SparseEdgeObs::new(subs, indels)
}
