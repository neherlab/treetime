use eyre::Report;
use indexmap::IndexMap;
use itertools::{Itertools, izip};
use std::collections::BTreeMap;
use treetime_graph::clades::{CladeNode, TipIds, clade_keys};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_graph::schedule::GraphSchedule;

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

pub(crate) fn graph_clade_keys<'a>(
  graph: &Graph,
  names: &'a NodeNames,
  ids: &mut TipIds<'a>,
) -> Result<IndexMap<GraphNodeKey, Vec<usize>>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  schedule.require_tree()?;
  let preorder = schedule.preorder();
  let positions: NodeMap<usize> = preorder.iter().enumerate().map(|(index, &key)| (key, index)).collect();
  let nodes = preorder.iter().map(|&key| CladeNode {
    parent: schedule.parents(key).first().map(|(parent, _)| positions[parent]),
    tip: schedule.children(key).is_empty().then(|| &names[key]),
  });
  let keys = clade_keys(nodes, ids);
  Ok(izip!(preorder.iter().copied(), keys).collect())
}
