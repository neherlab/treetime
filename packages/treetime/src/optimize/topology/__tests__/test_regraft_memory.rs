#[cfg(test)]
mod tests {
  use crate::optimize::topology::regraft::RegraftMemory;
  use eyre::Report;
  use helpers::{edge_above, node, tree};
  use std::collections::BTreeSet;

  #[test]
  fn test_regraft_memory_walks_every_subtree_until_a_round_has_moved_something() -> Result<(), Report> {
    let (graph, _) = tree()?;
    let mut memory = RegraftMemory::default();
    assert!(graph.get_edges().all(|edge| memory.due(edge.key())));

    let domains = graph
      .get_edges()
      .map(|edge| (edge.key(), vec![edge.source(), edge.target()]))
      .collect();
    memory.record(domains, BTreeSet::new(), BTreeSet::new());
    assert!(graph.get_edges().all(|edge| memory.due(edge.key())));
    Ok(())
  }

  #[test]
  fn test_regraft_memory_walks_the_subtrees_whose_walk_read_a_touched_node() -> Result<(), Report> {
    let (graph, names) = tree()?;
    let mut memory = RegraftMemory::default();
    let [a, c, d, e] = ["A", "C", "D", "E"].map(|name| edge_above(&graph, &names, name).unwrap());
    let domains = vec![
      (a, vec![node(&graph, &names, "A"), node(&graph, &names, "AB")]),
      (c, vec![node(&graph, &names, "C"), node(&graph, &names, "CD")]),
      (d, vec![node(&graph, &names, "D")]),
    ];
    memory.record(
      domains,
      BTreeSet::from([d]),
      BTreeSet::from([node(&graph, &names, "AB")]),
    );
    assert!(memory.due(a), "its walk read the touched node");
    assert!(!memory.due(c), "its walk read no touched node");
    assert!(memory.due(d), "its proposed move was crowded out");
    assert!(memory.due(e), "it was never walked");
    Ok(())
  }

  #[test]
  fn test_regraft_memory_touches_the_ends_of_relinked_edges() -> Result<(), Report> {
    let (mut graph, names) = tree()?;
    let mut memory = RegraftMemory::default();
    let c = edge_above(&graph, &names, "C")?;
    let e = edge_above(&graph, &names, "E")?;
    let domains = vec![
      (c, vec![node(&graph, &names, "C"), node(&graph, &names, "CD")]),
      (e, vec![node(&graph, &names, "E"), node(&graph, &names, "root")]),
    ];
    memory.record(domains, BTreeSet::new(), BTreeSet::from([node(&graph, &names, "A")]));
    assert!(!memory.due(c));
    assert!(!memory.due(e));

    let before = RegraftMemory::links(&graph);
    graph.reparent_edge(e, node(&graph, &names, "AB"))?;
    graph.build()?;
    memory.touch_relinked(&before, &graph);
    assert!(!memory.due(c));
    assert!(memory.due(e));
    Ok(())
  }

  mod helpers {
    use crate::test_utils::find_node_key_by_name;
    use eyre::Report;
    use treetime_graph::edge::GraphEdgeKey;
    use treetime_graph::graph::Graph;
    use treetime_graph::node::GraphNodeKey;
    use treetime_graph::node_names::NodeNames;
    use treetime_io::nwk::nwk_read;

    const TREE: &str = "((A:1,B:1)AB:1,(C:1,D:1)CD:1,E:1)root;";

    pub(super) fn tree() -> Result<(Graph, NodeNames), Report> {
      let parsed = nwk_read(TREE.as_bytes())?;
      Ok((parsed.graph, parsed.names))
    }

    pub(super) fn edge_above(graph: &Graph, names: &NodeNames, name: &str) -> Result<GraphEdgeKey, Report> {
      Ok(graph.node_parent(node(graph, names, name))?.unwrap().1)
    }

    pub(super) fn node(graph: &Graph, names: &NodeNames, name: &str) -> GraphNodeKey {
      find_node_key_by_name(graph, names, name).unwrap()
    }
  }
}
