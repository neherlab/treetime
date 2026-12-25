#[cfg(test)]
pub(super) mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
  use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeObs};
  use crate::prune::prune::prune_nodes;
  use crate::seq::mutation::Sub;
  use crate::test_utils::node_keys_named;
  use crate::test_utils::sparse_topology_partitions;
  use crate::test_utils::{find_edge_key, fitch_edge_obs};
  use eyre::Report;
  use helpers::*;
  use itertools::Itertools;
  use maplit::btreeset;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::keymap;
  use treetime_graph::scope::Inheritance;

  use treetime_graph::graph::Graph;
  use treetime_graph::node_names::NodeNames;

  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkNodeComments, NwkWriteOptions, nwk_read, nwk_write_str};
  use treetime_primitives::AsciiChar;
  use treetime_primitives::seq;

  #[rustfmt::skip]
  #[rstest]
  #[case::zero_threshold_keeps_a_zero_length_leaf(  "(A:0.0,B:0.1)root;",                     Some(0.0),  &[], "(A:0,B:0.1)root;")]
  #[case::short_leaf_edges_stay(                    "(A:0.00001,B:0.1)root;",                 Some(0.001), &[], "(A:1.0e-5,B:0.1)root;")]
  #[case::internal_edge_at_the_threshold_stays(     "((A:0.1,B:0.1)X:0.05,C:0.1)root;",       Some(0.05), &[], "((A:0.1,B:0.1)X:0.05,C:0.1)root;")]
  #[case::nothing_requested_is_a_noop(              "(A:0.1,B:0.2,C:0.3)root;",               None,       &[], "(A:0.1,B:0.2,C:0.3)root;")]
  #[case::short_internal_edges_merge_into_parents(
    "(((A:0,B:0.1)internal1:0.00002,(C:0.00003,D:0.1)internal2:0.1)internal3:0.00004,E:0.00005)root;",
    Some(0.01), &[],
    "(E:5.0e-5,(C:3.0e-5,D:0.1)internal2:0.10004,A:6.000000000000001e-5,B:0.10006000000000001)root;",
  )]
  #[case::named_leaf(                               "(A:0.1,B:0.2,C:0.3)root;",               None, &["B"],             "(A:0.1,C:0.3)root;")]
  #[case::named_internal_node(                      "((A:0.1,B:0.2)internal:0.3,C:0.4)root;", None, &["internal"],      "(C:0.4,A:0.4,B:0.5)root;")]
  #[case::named_internal_node_and_leaf(             "((A:0.1,B:0.2)internal:0.3,C:0.4,D:0.5)root;", None, &["internal", "D"], "(C:0.4,A:0.4,B:0.5)root;")]
  #[case::named_leaf_leaves_a_unary_parent_merged(  "(((A:0.1,B:0.2)i1:0.3,C:0.4)i2:0.5,D:0.6)root;", None, &["A"], "((C:0.4,B:0.5)i2:0.5,D:0.6)root;")]
  #[case::every_leaf_named_keeps_the_root(          "(A:0.1,B:0.2)root;",                     None, &["A", "B"],        "root;")]
  #[trace]
  fn test_prune_nodes_by_length_and_name(
    #[case] nwk: &str,
    #[case] threshold: Option<f64>,
    #[case] prune_names: &[&str],
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let (mut graph, names, mut partitions, mut branch_lengths) = create_test_graph_with_named_edge_mutations(nwk, &[])?;
    let prune_keys = node_keys_named(&graph, &names, prune_names);

    prune_nodes(&mut graph, &mut partitions, threshold, false, &prune_keys, &mut branch_lengths)?;

    assert_eq!(expected, newick(&graph, &names, &branch_lengths)?);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::mutated_leaf_edges_stay(
    "(A:0.1,B:0.1)root;",
    &[("root", "A", None), ("root", "B", Some(2))],
    None,
    true,
    "(A:0.1,B:0.1)root;",
  )]
  #[case::empty_internal_edge_merges(
    "((A:0.1,B:0.1)internal:0.1)root;",
    &[("root", "internal", None), ("internal", "A", Some(1)), ("internal", "B", Some(2))],
    None,
    true,
    "(A:0.2,B:0.2)root;",
  )]
  #[case::edge_without_observations_stays(
    "((A:0.1)internal:0.1)root;",
    &[("internal", "A", Some(1))],
    None,
    true,
    "((A:0.1)internal:0.1)root;",
  )]
  #[case::zero_substitution_edges_merge(
    "(((C:0.1,D:0.1)internal3:0.1,A:0.1)internal1:0.1,(B:0.1)internal2:0.1)root;",
    &[("root", "internal1", Some(2)), ("root", "internal2", Some(0)), ("internal1", "A", Some(1)), ("internal1", "internal3", Some(0)), ("internal2", "B", Some(0)), ("internal3", "C", Some(1)), ("internal3", "D", Some(2))],
    None,
    true,
    "((A:0.1,C:0.2,D:0.2)internal1:0.1,B:0.2)root;",
  )]
  #[case::short_and_empty_edges_merge_together(
    "((A:0.1)internal1:0.001,(B:0.1)internal2:0.1)root;",
    &[("root", "internal1", Some(1)), ("root", "internal2", None), ("internal1", "A", None), ("internal2", "B", Some(2))],
    Some(0.01),
    true,
    "(A:0.101,B:0.2)root;",
  )]
  #[case::zero_substitution_edges_stay_without_the_flag(
    "(((C:0.1,D:0.1)internal3:0.1,A:0.1)internal1:0.1,(B:0.1)internal2:0.1)root;",
    &[("root", "internal1", Some(2)), ("root", "internal2", Some(0)), ("internal1", "A", Some(1)), ("internal1", "internal3", Some(0)), ("internal2", "B", Some(0)), ("internal3", "C", Some(1)), ("internal3", "D", Some(2))],
    None,
    false,
    "(((C:0.1,D:0.1)internal3:0.1,A:0.1)internal1:0.1,(B:0.1)internal2:0.1)root;",
  )]
  #[trace]
  fn test_prune_nodes_prune_empty_merges_internal_edges_without_substitutions_only_when_set(
    #[case] nwk: &str,
    #[case] edge_mutations: &[(&str, &str, Option<usize>)],
    #[case] threshold: Option<f64>,
    #[case] prune_empty: bool,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let (mut graph, names, mut partitions, mut branch_lengths) =
      create_test_graph_with_named_edge_mutations(nwk, edge_mutations)?;

    prune_nodes(&mut graph, &mut partitions, threshold, prune_empty, &btreeset! {}, &mut branch_lengths)?;

    assert_eq!(expected, newick(&graph, &names, &branch_lengths)?);
    Ok(())
  }

  #[test]
  fn test_prune_nodes_empty_graph() -> Result<(), Report> {
    let mut graph = Graph::new();
    let mut branch_lengths: EdgeMap<Option<f64>> = keymap! {};

    prune_nodes(
      &mut graph,
      &mut vec![],
      Some(0.0),
      false,
      &btreeset! {},
      &mut branch_lengths,
    )?;

    assert!(graph.get_nodes().next().is_none());
    Ok(())
  }

  pub(crate) mod helpers {
    use super::*;
    use treetime_graph::key_map::EdgeMap;
    use treetime_graph::keymap;
    use treetime_graph::node_names::NodeNames;

    pub(crate) fn newick(
      graph: &Graph,
      names: &NodeNames,
      branch_lengths: &EdgeMap<Option<f64>>,
    ) -> Result<String, Report> {
      nwk_write_str(
        &GraphSchedule::new(graph)?.into_tree()?,
        names,
        branch_lengths,
        &NwkWriteOptions::default(),
        &NwkNodeComments::new(),
      )
    }

    pub(crate) fn c(b: u8) -> AsciiChar {
      AsciiChar::from_byte_unchecked(b)
    }

    pub(crate) fn nuc_partition(graph: &Graph) -> Result<PartitionMarginalSparse, Report> {
      let alphabet = Alphabet::new(AlphabetName::Nuc)?;
      let length = 100;
      Ok(PartitionMarginalSparse {
        root_sequence: seq![c(b'A'); length],
        obs_nodes: graph
          .get_nodes()
          .map(|node| (node.key(), SparseNodeObs::empty(&alphabet)))
          .collect(),
        obs_edges: keymap! {},
        alphabet,
        length,
        total_length: length,
        inheritance: Inheritance::ALL,
      })
    }

    pub(crate) fn create_test_graph_with_named_edge_mutations(
      nwk: &str,
      edge_mutations: &[(&str, &str, Option<usize>)],
    ) -> Result<(Graph, NodeNames, Vec<SparseReconstruction>, EdgeMap<Option<f64>>), Report> {
      let nwk_parsed = nwk_read(nwk.as_bytes())?;
      let names = nwk_parsed.names;
      let graph = nwk_parsed.graph;
      let partitions = if edge_mutations.is_empty() {
        vec![]
      } else {
        let mut partition = nuc_partition(&graph)?;
        for (source_name, target_name, num_muts) in edge_mutations {
          let edge_key = find_edge_key(&graph, &names, source_name, target_name).expect("the edge exists");
          let obs = num_muts.map_or_else(SparseEdgeObs::default, |n| {
            fitch_edge_obs((0..n).map(|i| Sub::new(c(b'A'), i, c(b'T')).unwrap()).collect_vec())
          });
          partition.obs_edges.insert(edge_key, obs);
        }
        sparse_topology_partitions(vec![partition])
      };
      Ok((graph, names, partitions, nwk_parsed.branch_lengths))
    }
  }
}
