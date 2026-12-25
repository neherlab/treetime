#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::optimize::topology::merge_shared_mutations::merge_shared_mutation_branches;
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::alignment_indels::sparse_alignment_groups;
  use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
  use crate::partition::storage::sparse::SparseEdgeObs;
  use crate::prune::__tests__::test_prune::tests::helpers::*;
  use crate::prune::prune::{collapse_sparse_edges_from_leaf_recursive, get_edge_num_muts, prune_nodes};
  use crate::seq::mutation::Sub;
  use crate::test_utils::node_keys_named;
  use crate::test_utils::sparse_topology_partitions;
  use crate::test_utils::{deletion, find_edge_key, find_node_key_by_name, fitch_edge_obs, insertion, sparse_edge_obs};
  use eyre::Report;
  use treetime_graph::keymap;
  use treetime_graph::scope::Inheritance;

  use pretty_assertions::assert_eq;
  use rstest::rstest;

  use treetime_graph::graph::Graph;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::seq;

  #[rustfmt::skip]
  #[rstest]
  #[case::removes_the_unary_ancestors(  "(((A:0.1)internal2:0.1)internal1:0.1,B:0.2,C:0.3)root;", "internal2", "(B:0.2,C:0.3)root;")]
  #[case::merges_a_parent_left_unary(   "((A:0.1,B:0.1)internal1:0.1)root;",                     "internal1", "(B:0.2)root;")]
  #[case::stops_at_the_root(            "(A:0.1)root;",                                          "root",      "root;")]
  #[trace]
  fn test_collapse_sparse_edges_from_leaf_recursive(
    #[case] nwk: &str,
    #[case] parent: &str,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let nwk_parsed = nwk_read(nwk.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut partitions: Vec<SparseReconstruction> = vec![];
    let a_inbound_edge = find_edge_key(&graph, &names, parent, "A").expect("the edge to A exists");
    let groups = sparse_alignment_groups(&partitions)?;

    collapse_sparse_edges_from_leaf_recursive(&mut graph, &mut partitions, &groups, a_inbound_edge, &mut branch_lengths)?;

    assert_eq!(expected, newick(&graph, &names, &branch_lengths)?);
    Ok(())
  }

  #[test]
  fn test_get_edge_num_muts_tells_an_unobserved_edge_from_one_without_substitutions() -> Result<(), Report> {
    let (graph, names, partitions, _) =
      create_test_graph_with_named_edge_mutations("(A:0.1,B:0.1)root;", &[("root", "B", Some(0))])?;
    let edge = |target: &str| find_edge_key(&graph, &names, "root", target).expect("the edge exists");

    assert_eq!(
      (None, Some(0)),
      (get_edge_num_muts(&partitions, edge("A"))?, get_edge_num_muts(&partitions, edge("B"))?)
    );
    Ok(())
  }

  #[test]
  fn test_collapse_edge_compose_non_overlapping() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)internal:0.1)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut graph: Graph = graph;

    let root_internal_edge_key = find_edge_key(&graph, &names, "root", "internal").unwrap();
    let internal_a_edge_key = find_edge_key(&graph, &names, "internal", "A").unwrap();
    let internal_b_edge_key = find_edge_key(&graph, &names, "internal", "B").unwrap();

    let mut partition = nuc_partition(&graph)?;

    partition.obs_edges.insert(
      root_internal_edge_key,
      fitch_edge_obs(vec![
        Sub::new(c(b'A'), 0_usize, c(b'T'))?,
        Sub::new(c(b'A'), 1_usize, c(b'C'))?,
      ]),
    );
    partition.obs_edges.insert(
      internal_a_edge_key,
      fitch_edge_obs(vec![
        Sub::new(c(b'G'), 2_usize, c(b'T'))?,
        Sub::new(c(b'C'), 3_usize, c(b'A'))?,
      ]),
    );
    partition
      .obs_edges
      .insert(internal_b_edge_key, SparseEdgeObs::default());

    let mut partitions = sparse_topology_partitions(vec![partition]);

    let prune_keys = node_keys_named(&graph, &names, &["internal"]);

    prune_nodes(
      &mut graph,
      &mut partitions,
      None,
      false,
      &prune_keys,
      &mut branch_lengths,
    )?;

    assert_eq!(graph.get_nodes().count(), 3);
    assert_eq!(graph.get_edges().count(), 2);

    let partition = &partitions[0].partition;
    let mut a_muts_count = 0;
    let mut b_muts_count = 0;
    for edge in graph.get_edges() {
      let edge_key = edge.key();
      let target_key = edge.target();
      let target_name = graph.get_node(target_key).map(|n| names[n.key()].to_owned());

      if let Some(edge_partition) = partition.obs_edges.get(edge_key) {
        if target_name.as_deref() == Some("A") {
          a_muts_count = edge_partition.fitch_subs().len();
        } else if target_name.as_deref() == Some("B") {
          b_muts_count = edge_partition.fitch_subs().len();
        }
      }
    }

    assert_eq!(a_muts_count, 4);
    assert_eq!(b_muts_count, 2);

    Ok(())
  }

  #[test]
  fn test_collapse_edge_compose_chain() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)internal:0.1)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut graph: Graph = graph;

    let root_internal_edge_key = find_edge_key(&graph, &names, "root", "internal").unwrap();
    let internal_a_edge_key = find_edge_key(&graph, &names, "internal", "A").unwrap();
    let internal_b_edge_key = find_edge_key(&graph, &names, "internal", "B").unwrap();

    let mut partition = nuc_partition(&graph)?;

    partition.obs_edges.insert(
      root_internal_edge_key,
      fitch_edge_obs(vec![Sub::new(c(b'A'), 0_usize, c(b'G'))?]),
    );
    partition.obs_edges.insert(
      internal_a_edge_key,
      fitch_edge_obs(vec![Sub::new(c(b'G'), 0_usize, c(b'T'))?]),
    );
    partition
      .obs_edges
      .insert(internal_b_edge_key, SparseEdgeObs::default());

    let mut partitions = sparse_topology_partitions(vec![partition]);
    let prune_keys = node_keys_named(&graph, &names, &["internal"]);
    prune_nodes(
      &mut graph,
      &mut partitions,
      None,
      false,
      &prune_keys,
      &mut branch_lengths,
    )?;

    let partition = &partitions[0].partition;
    for edge in graph.get_edges() {
      let edge_key = edge.key();
      let target_key = edge.target();
      let target_name = graph.get_node(target_key).map(|n| names[n.key()].to_owned());

      if target_name.as_deref() == Some("A") {
        let edge_partition = &partition.obs_edges[&edge_key];
        assert_eq!(edge_partition.fitch_subs().len(), 1);
        assert_eq!(edge_partition.fitch_subs()[0].reff(), c(b'A'));
        assert_eq!(edge_partition.fitch_subs()[0].qry(), c(b'T'));
      }
    }

    Ok(())
  }

  #[test]
  fn test_collapse_edge_compose_cancellation() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)internal:0.1)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut graph: Graph = graph;

    let root_internal_edge_key = find_edge_key(&graph, &names, "root", "internal").unwrap();
    let internal_a_edge_key = find_edge_key(&graph, &names, "internal", "A").unwrap();
    let internal_b_edge_key = find_edge_key(&graph, &names, "internal", "B").unwrap();

    let mut partition = nuc_partition(&graph)?;

    partition.obs_edges.insert(
      root_internal_edge_key,
      fitch_edge_obs(vec![Sub::new(c(b'A'), 0_usize, c(b'G'))?]),
    );
    partition.obs_edges.insert(
      internal_a_edge_key,
      fitch_edge_obs(vec![Sub::new(c(b'G'), 0_usize, c(b'A'))?]),
    );
    partition
      .obs_edges
      .insert(internal_b_edge_key, SparseEdgeObs::default());

    let mut partitions = sparse_topology_partitions(vec![partition]);
    let prune_keys = node_keys_named(&graph, &names, &["internal"]);
    prune_nodes(
      &mut graph,
      &mut partitions,
      None,
      false,
      &prune_keys,
      &mut branch_lengths,
    )?;

    let partition = &partitions[0].partition;
    for edge in graph.get_edges() {
      let edge_key = edge.key();
      let target_key = edge.target();
      let target_name = graph.get_node(target_key).map(|n| names[n.key()].to_owned());

      if target_name.as_deref() == Some("A") {
        let edge_partition = &partition.obs_edges[&edge_key];
        assert_eq!(edge_partition.fitch_subs().len(), 0);
      }
    }

    Ok(())
  }

  #[test]
  fn test_collapse_edge_compose_multiple_partitions() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)internal:0.1)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut graph: Graph = graph;

    let root_internal_edge_key = find_edge_key(&graph, &names, "root", "internal").unwrap();
    let internal_a_edge_key = find_edge_key(&graph, &names, "internal", "A").unwrap();
    let internal_b_edge_key = find_edge_key(&graph, &names, "internal", "B").unwrap();

    let mut partition1 = nuc_partition(&graph)?;
    partition1.obs_edges.insert(
      root_internal_edge_key,
      fitch_edge_obs(vec![Sub::new(c(b'A'), 0_usize, c(b'T'))?]),
    );
    partition1.obs_edges.insert(
      internal_a_edge_key,
      fitch_edge_obs(vec![Sub::new(c(b'G'), 1_usize, c(b'C'))?]),
    );
    partition1
      .obs_edges
      .insert(internal_b_edge_key, SparseEdgeObs::default());

    let mut partition2 = nuc_partition(&graph)?;
    partition2.obs_edges.insert(
      root_internal_edge_key,
      fitch_edge_obs(vec![
        Sub::new(c(b'C'), 10_usize, c(b'A'))?,
        Sub::new(c(b'T'), 11_usize, c(b'G'))?,
      ]),
    );
    partition2.obs_edges.insert(
      internal_a_edge_key,
      fitch_edge_obs(vec![Sub::new(c(b'A'), 12_usize, c(b'T'))?]),
    );
    partition2
      .obs_edges
      .insert(internal_b_edge_key, SparseEdgeObs::default());

    let mut partitions = sparse_topology_partitions(vec![partition1, partition2]);

    let prune_keys = node_keys_named(&graph, &names, &["internal"]);

    prune_nodes(
      &mut graph,
      &mut partitions,
      None,
      false,
      &prune_keys,
      &mut branch_lengths,
    )?;

    let p1 = &partitions[0].partition;
    let p2 = &partitions[1].partition;

    for edge in graph.get_edges() {
      let edge_key = edge.key();
      let target_key = edge.target();
      let target_name = graph.get_node(target_key).map(|n| names[n.key()].to_owned());

      if target_name.as_deref() == Some("A") {
        assert_eq!(p1.obs_edges[&edge_key].fitch_subs().len(), 2);
        assert_eq!(p2.obs_edges[&edge_key].fitch_subs().len(), 3);
      }
    }

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::both_known(        "((A:0.2,B:0.1)internal:0.3)root;",     "(A:0.5,B:0.4)root;")]
  #[case::small_lengths(     "((A:2e-10,B:3e-10)internal:1e-10)root;", "(A:3.0e-10,B:4.0e-10)root;")]
  #[case::unknown_child(     "((A,B:0.2)internal:0.5)root;",         "(A,B:0.7)root;")]
  #[case::unknown_parent(    "((A:0.3,B:0.2)internal)root;",         "(A:0.3,B:0.2)root;")]
  #[case::both_unknown(      "((A,B)internal)root;",                 "(A,B)root;")]
  #[trace]
  fn test_collapse_edge_branch_length_adds_the_parent_length_to_each_child(
    #[case] nwk: &str,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let nwk_parsed = nwk_read(nwk.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let prune_keys = node_keys_named(&graph, &names, &["internal"]);

    prune_nodes(&mut graph, &mut vec![], None, false, &prune_keys, &mut branch_lengths)?;

    assert_eq!(expected, newick(&graph, &names, &branch_lengths)?);
    Ok(())
  }

  #[test]
  fn test_prune_then_merge_exposes_hidden_polytomy() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)I:1e-8,C:0.1,D:0.1)root;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut graph: Graph = graph;

    let mut partition = nuc_partition(&graph)?;

    let pi_key = find_edge_key(&graph, &names, "root", "I").unwrap();
    partition.obs_edges.insert(pi_key, SparseEdgeObs::default());

    let ia_key = find_edge_key(&graph, &names, "I", "A").unwrap();
    partition
      .obs_edges
      .insert(ia_key, fitch_edge_obs(vec![Sub::new(c(b'A'), 0_usize, c(b'T'))?]));

    let ib_key = find_edge_key(&graph, &names, "I", "B").unwrap();
    partition
      .obs_edges
      .insert(ib_key, fitch_edge_obs(vec![Sub::new(c(b'A'), 0_usize, c(b'T'))?]));

    let pc_key = find_edge_key(&graph, &names, "root", "C").unwrap();
    partition
      .obs_edges
      .insert(pc_key, fitch_edge_obs(vec![Sub::new(c(b'A'), 0_usize, c(b'T'))?]));

    let pd_key = find_edge_key(&graph, &names, "root", "D").unwrap();
    partition
      .obs_edges
      .insert(pd_key, fitch_edge_obs(vec![Sub::new(c(b'A'), 5_usize, c(b'T'))?]));

    let mut partitions = sparse_topology_partitions(vec![partition]);

    let prune_keys = node_keys_named(&graph, &names, &[]);

    prune_nodes(
      &mut graph,
      &mut partitions,
      Some(1e-6),
      false,
      &prune_keys,
      &mut branch_lengths,
    )?;
    assert!(
      find_node_key_by_name(&graph, &names, "I").is_none(),
      "I should be collapsed by prune"
    );

    let merged = merge_shared_mutation_branches(&mut graph, &mut names, &mut partitions, &mut branch_lengths)?;
    graph.build()?;

    assert_eq!(merged, 1, "one group merge should place A, B, C under one node");

    let root_key = find_node_key_by_name(&graph, &names, "root").unwrap();
    let root_node = graph.get_node(root_key).unwrap();
    assert_eq!(root_node.degree_out(), 2);

    assert!(find_node_key_by_name(&graph, &names, "D").is_some());

    Ok(())
  }

  #[test]
  fn test_collapse_edge_indel_preservation() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)internal:0.1)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut graph: Graph = graph;

    let root_internal_edge_key = find_edge_key(&graph, &names, "root", "internal").unwrap();
    let internal_a_edge_key = find_edge_key(&graph, &names, "internal", "A").unwrap();
    let internal_b_edge_key = find_edge_key(&graph, &names, "internal", "B").unwrap();

    let mut partition = nuc_partition(&graph)?;
    let parent_indel = deletion((10, 15), [c(b'A'), c(b'C'), c(b'G'), c(b'T'), c(b'A')].as_slice());
    let child_indel = insertion((20, 23), [c(b'G'), c(b'G'), c(b'C')].as_slice());

    partition
      .obs_edges
      .insert(root_internal_edge_key, sparse_edge_obs(vec![], vec![parent_indel]));
    partition
      .obs_edges
      .insert(internal_a_edge_key, sparse_edge_obs(vec![], vec![child_indel]));
    partition
      .obs_edges
      .insert(internal_b_edge_key, SparseEdgeObs::default());

    let mut partitions = sparse_topology_partitions(vec![partition]);
    let prune_keys = node_keys_named(&graph, &names, &["internal"]);
    prune_nodes(
      &mut graph,
      &mut partitions,
      None,
      false,
      &prune_keys,
      &mut branch_lengths,
    )?;

    let partition = &partitions[0].partition;
    for edge in graph.get_edges() {
      let edge_key = edge.key();
      let target_key = edge.target();
      let target_name = graph.get_node(target_key).map(|n| names[n.key()].to_owned());

      if target_name.as_deref() == Some("A") {
        let edge_partition = &partition.obs_edges[&edge_key];
        assert_eq!(edge_partition.indels.len(), 2);
        assert_eq!(edge_partition.indels[0].range, (10, 15));
        assert!(edge_partition.indels[0].is_deletion());
        assert_eq!(edge_partition.indels[1].range, (20, 23));
        assert!(!edge_partition.indels[1].is_deletion());
      } else if target_name.as_deref() == Some("B") {
        let edge_partition = &partition.obs_edges[&edge_key];
        assert_eq!(edge_partition.indels.len(), 1);
        assert_eq!(edge_partition.indels[0].range, (10, 15));
      }
    }

    Ok(())
  }
}
