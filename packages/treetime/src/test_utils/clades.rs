use eyre::Report;
use indexmap::IndexMap;
use itertools::Itertools;
use std::collections::BTreeMap;
use treetime_graph::clades::{TipIds, graph_clade_keys};
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;

pub(crate) fn graph_clade_names<'a>(
  graph: &Graph,
  names: &'a NodeNames,
) -> Result<IndexMap<GraphNodeKey, Vec<&'a str>>, Report> {
  let mut ids = TipIds::default();
  let keys = graph_clade_keys(graph, names, &mut ids)?;
  let tip_names: BTreeMap<usize, &'a str> = graph
    .get_leaves()
    .map(|leaf| {
      let name = &names[leaf.key()];
      (ids.id(name), name)
    })
    .collect();
  Ok(
    keys
      .into_iter()
      .map(|(node, key)| (node, key.iter().map(|id| tip_names[id]).sorted().collect()))
      .collect(),
  )
}
