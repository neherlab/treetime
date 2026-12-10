#[cfg(test)]
mod tests {
  use self::helpers::{clades_by_name, matches_by_name, named_tree};
  use crate::test_utils::graph_clade_keys;
  use crate::test_utils::graph_clade_names;
  use eyre::Report;
  use maplit::btreemap;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use treetime_graph::clades::TipIds;
  use treetime_utils::assert_error;

  const NODES: &[&str] = &["root", "AB", "A", "B", "C"];
  const EDGES: &[(&str, &str)] = &[("root", "AB"), ("root", "C"), ("AB", "A"), ("AB", "B")];

  #[test]
  fn test_clades_graph_names_hold_the_sorted_tips_below_each_node() -> Result<(), Report> {
    let (graph, names) = named_tree(
      &["root", "ZY", "Z", "Y", "X"],
      &[("root", "ZY"), ("root", "X"), ("ZY", "Z"), ("ZY", "Y")],
    )?;

    let clades = graph_clade_names(&graph, &names)?;

    let expected = btreemap! {
      "root" => vec!["X", "Y", "Z"],
      "ZY"   => vec!["Y", "Z"],
      "Z"    => vec!["Z"],
      "Y"    => vec!["Y"],
      "X"    => vec!["X"],
    };
    assert_eq!(expected, clades_by_name(&clades, &names));
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::reordered_children(
    &["C", "B", "root", "A", "AB"],
    &[("root", "C"), ("AB", "B"), ("root", "AB"), ("AB", "A")],
    btreemap! {"root" => Some("root"), "AB" => Some("AB"), "A" => Some("A"), "B" => Some("B"), "C" => Some("C")},
  )]
  #[case::different_clades(
    &["root", "AC", "A", "B", "C"],
    &[("root", "AC"), ("root", "B"), ("AC", "A"), ("AC", "C")],
    btreemap! {"root" => Some("root"), "AB" => None,       "A" => Some("A"), "B" => Some("B"), "C" => Some("C")},
  )]
  #[trace]
  fn test_clades_keys_of_two_trees_compare_through_one_interner(
    #[case] other_nodes: &[&str],
    #[case] other_edges: &[(&str, &str)],
    #[case] expected: BTreeMap<&str, Option<&str>>,
  ) -> Result<(), Report> {
    let (graph, names) = named_tree(NODES, EDGES)?;
    let (other_graph, other_names) = named_tree(other_nodes, other_edges)?;
    let mut ids = TipIds::default();

    let keys = graph_clade_keys(&graph, &names, &mut ids)?;
    let other_keys = graph_clade_keys(&other_graph, &other_names, &mut ids)?;

    assert_eq!(expected, matches_by_name(&keys, &names, &other_keys, &other_names));
    Ok(())
  }

  #[test]
  fn test_clades_graph_keys_reject_a_node_with_two_parents() -> Result<(), Report> {
    let (graph, names) = named_tree(
      &["root", "X", "Y", "A"],
      &[("root", "X"), ("root", "Y"), ("X", "A"), ("Y", "A")],
    )?;

    assert_error!(
      graph_clade_keys(&graph, &names, &mut TipIds::default()),
      "The graph is not a tree: node 3 has 2 parents, but a node of a tree has at most one"
    );
    Ok(())
  }

  mod helpers {
    use eyre::Report;
    use indexmap::IndexMap;
    use std::collections::BTreeMap;
    use treetime_graph::clades::first_node_by_key;
    use treetime_graph::graph::Graph;
    use treetime_graph::node::GraphNodeKey;
    use treetime_graph::node_names::NodeNames;

    pub(super) fn named_tree(nodes: &[&str], edges: &[(&str, &str)]) -> Result<(Graph, NodeNames), Report> {
      let mut graph = Graph::new();
      let keys: BTreeMap<_, _> = nodes.iter().map(|&name| (name, graph.add_node())).collect();
      for (source, target) in edges {
        graph.add_edge(keys[source], keys[target])?;
      }
      graph.build()?;
      let input = keys.iter().map(|(&name, &key)| (key, Some(name.to_owned()))).collect();
      let names = NodeNames::from_input(input, &graph)?.names;
      Ok((graph, names))
    }

    pub(super) fn clades_by_name<'a>(
      clades: &IndexMap<GraphNodeKey, Vec<&'a str>>,
      names: &'a NodeNames,
    ) -> BTreeMap<&'a str, Vec<&'a str>> {
      clades
        .iter()
        .map(|(&node, tips)| (&names[node], tips.clone()))
        .collect()
    }

    pub(super) fn matches_by_name<'a>(
      keys: &IndexMap<GraphNodeKey, Vec<usize>>,
      names: &'a NodeNames,
      other_keys: &IndexMap<GraphNodeKey, Vec<usize>>,
      other_names: &'a NodeNames,
    ) -> BTreeMap<&'a str, Option<&'a str>> {
      let other_nodes = first_node_by_key(other_keys.iter().map(|(&node, key)| (node, key.as_slice())));
      keys
        .iter()
        .map(|(&node, key)| {
          let other = other_nodes.get(key.as_slice()).map(|&other| &other_names[other]);
          (&names[node], other)
        })
        .collect()
    }
  }
}
