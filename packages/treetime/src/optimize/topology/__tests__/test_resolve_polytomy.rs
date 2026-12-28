#[cfg(test)]
mod tests {
  use crate::optimize::indel::IndelPolicy;
  use crate::optimize::params::TopologyOps;
  use crate::optimize::topology::merge_shared_mutations::MergeLedger;
  use crate::optimize::topology::resolve_polytomy::resolve_polytomies;
  use crate::partition::marginal::sparse::partition::{FoldTolerance, PartitionMarginalSparse};
  use crate::seq::mutation::Sub;
  use crate::test_utils::sparse_topology_partition;
  use crate::test_utils::{find_node_key_by_name, fitch_edge_obs};
  use eyre::Report;
  use helpers::{reversion_present, sub, total_subs};
  use pretty_assertions::assert_eq;

  use treetime_graph::graph::Graph;

  use treetime_graph::scope::Inheritance;

  use treetime_graph::node_names::NodeNames;
  use treetime_io::nwk::nwk_read;

  const NWK: &str = "(((C1:0.1,C2:0.1,C3:0.1)V:0.2)U:0.1)root:0.0;";

  #[test]
  fn test_resolve_polytomy_merge_hoist_retire_worked_example() -> Result<(), Report> {
    let nwk_parsed = nwk_read(NWK.as_bytes())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let (partition, node_states) = helpers::make_partition(
      &graph,
      &names,
      100,
      &[
        ("U", "V", vec![sub(b'A', 0, b'T'), sub(b'C', 5, b'G')]),
        ("V", "C1", vec![sub(b'T', 0, b'A')]),
        ("V", "C2", vec![sub(b'T', 0, b'A')]),
        ("V", "C3", vec![]),
      ],
    );
    let mut sparse = vec![sparse_topology_partition(partition, node_states)];

    let mut branch_lengths = branch_lengths;
    let changed = resolve_polytomies(
      &mut graph,
      &mut names,
      &mut sparse,
      TopologyOps::default(),
      &mut branch_lengths,
      &mut MergeLedger::new(IndelPolicy::Include),
    )?;
    assert!(changed > 0);

    let p = &sparse[0].partition;
    assert_eq!(total_subs(&graph, p), 2);
    assert!(!reversion_present(&graph, p, &sub(b'T', 0, b'A')));

    for leaf in ["C1", "C2", "C3"] {
      assert!(
        find_node_key_by_name(&graph, &names, leaf).is_some(),
        "leaf {leaf} must survive"
      );
    }
    Ok(())
  }

  #[test]
  fn test_resolve_polytomy_incompatible_splits_five_to_four() -> Result<(), Report> {
    let nwk_parsed = nwk_read(NWK.as_bytes())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let (partition, node_states) = helpers::make_partition(
      &graph,
      &names,
      100,
      &[
        (
          "U",
          "V",
          vec![sub(b'A', 0, b'T'), sub(b'C', 5, b'G'), sub(b'G', 10, b'A')],
        ),
        ("V", "C1", vec![sub(b'T', 0, b'A')]),
        ("V", "C2", vec![sub(b'G', 5, b'C')]),
        ("V", "C3", vec![]),
      ],
    );
    let mut sparse = vec![sparse_topology_partition(partition, node_states)];

    let before = total_subs(&graph, &sparse[0].partition);
    let mut branch_lengths = branch_lengths;
    resolve_polytomies(
      &mut graph,
      &mut names,
      &mut sparse,
      TopologyOps::default(),
      &mut branch_lengths,
      &mut MergeLedger::new(IndelPolicy::Include),
    )?;
    let after = total_subs(&graph, &sparse[0].partition);

    assert_eq!(before, 5);
    assert_eq!(after, 4);
    Ok(())
  }

  #[test]
  fn test_resolve_polytomy_bifurcating_root_cross_root_reversion() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((G1:0.1,G2:0.1,A1:0.1,A2:0.1)V:0.1,S:0.1)root:0.0;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let (partition, node_states) = helpers::make_partition(
      &graph,
      &names,
      100,
      &[
        ("root", "S", vec![sub(b'A', 0, b'G')]),
        ("V", "G1", vec![sub(b'A', 0, b'G')]),
        ("V", "G2", vec![sub(b'A', 0, b'G')]),
        ("V", "A1", vec![]),
        ("V", "A2", vec![]),
      ],
    );
    let mut sparse = vec![sparse_topology_partition(partition, node_states)];

    let before = total_subs(&graph, &sparse[0].partition);
    let mut branch_lengths = branch_lengths;
    let changed = resolve_polytomies(
      &mut graph,
      &mut names,
      &mut sparse,
      TopologyOps::default(),
      &mut branch_lengths,
      &mut MergeLedger::new(IndelPolicy::Include),
    )?;
    let after = total_subs(&graph, &sparse[0].partition);

    assert_eq!(before, 3);
    assert!(changed > 0);
    assert_eq!(after, 1);
    assert!(!reversion_present(&graph, &sparse[0].partition, &sub(b'A', 0, b'G')));

    for leaf in ["G1", "G2", "A1", "A2", "S"] {
      assert!(
        find_node_key_by_name(&graph, &names, leaf).is_some(),
        "leaf {leaf} must survive"
      );
    }
    Ok(())
  }

  #[test]
  fn test_resolve_polytomy_retirement_preserves_preexisting_internal_node() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((((X1:0.1,X2:0.1)W:0.0,C1:0.1,C2:0.1)V:0.2)U:0.1)root:0.0;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let (partition, node_states) = helpers::make_partition(
      &graph,
      &names,
      100,
      &[
        ("U", "V", vec![sub(b'A', 0, b'T')]),
        ("V", "C1", vec![sub(b'T', 0, b'A')]),
        ("V", "C2", vec![sub(b'T', 0, b'A')]),
        ("V", "W", vec![]),
      ],
    );
    let mut sparse = vec![sparse_topology_partition(partition, node_states)];

    let mut branch_lengths = branch_lengths;
    resolve_polytomies(
      &mut graph,
      &mut names,
      &mut sparse,
      TopologyOps::default(),
      &mut branch_lengths,
      &mut MergeLedger::new(IndelPolicy::Include),
    )?;

    assert!(
      find_node_key_by_name(&graph, &names, "W").is_some(),
      "pre-existing internal node W must survive helper retirement"
    );
    for leaf in ["X1", "X2", "C1", "C2"] {
      assert!(
        find_node_key_by_name(&graph, &names, leaf).is_some(),
        "leaf {leaf} must survive"
      );
    }
    let p = &sparse[0].partition;
    assert_eq!(total_subs(&graph, p), 1);
    assert!(!reversion_present(&graph, p, &sub(b'T', 0, b'A')));
    Ok(())
  }

  #[test]
  fn test_resolve_polytomy_root_polytomy_skipped() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.1,B:0.1,C:0.1)root;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let (partition, node_states) = helpers::make_partition(
      &graph,
      &names,
      100,
      &[
        ("root", "A", vec![sub(b'A', 0, b'T')]),
        ("root", "B", vec![sub(b'C', 5, b'G')]),
        ("root", "C", vec![sub(b'G', 10, b'A')]),
      ],
    );
    let mut sparse = vec![sparse_topology_partition(partition, node_states)];
    let nodes_before = graph.get_nodes().count();

    let mut branch_lengths = branch_lengths;
    let changed = resolve_polytomies(
      &mut graph,
      &mut names,
      &mut sparse,
      TopologyOps::default(),
      &mut branch_lengths,
      &mut MergeLedger::new(IndelPolicy::Include),
    )?;

    assert_eq!(changed, 0);
    assert_eq!(graph.get_nodes().count(), nodes_before);
    assert_eq!(total_subs(&graph, &sparse[0].partition), 3);
    Ok(())
  }

  #[test]
  fn test_resolve_polytomy_no_change_without_reversions() -> Result<(), Report> {
    let nwk_parsed = nwk_read(NWK.as_bytes())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let (partition, node_states) = helpers::make_partition(
      &graph,
      &names,
      100,
      &[
        ("U", "V", vec![sub(b'A', 0, b'T')]),
        ("V", "C1", vec![sub(b'C', 5, b'G')]),
        ("V", "C2", vec![sub(b'G', 10, b'A')]),
        ("V", "C3", vec![sub(b'T', 15, b'A')]),
      ],
    );
    let mut sparse = vec![sparse_topology_partition(partition, node_states)];
    let nodes_before = graph.get_nodes().count();

    let mut branch_lengths = branch_lengths;
    let changed = resolve_polytomies(
      &mut graph,
      &mut names,
      &mut sparse,
      TopologyOps::default(),
      &mut branch_lengths,
      &mut MergeLedger::new(IndelPolicy::Include),
    )?;

    assert_eq!(changed, 0);
    assert_eq!(graph.get_nodes().count(), nodes_before);
    assert_eq!(total_subs(&graph, &sparse[0].partition), 4);
    Ok(())
  }

  mod helpers {
    use super::*;
    use crate::alphabet::alphabet::{Alphabet, AlphabetName};
    use crate::partition::storage::sparse::{SparseNodeObs, SparseNodeState};
    use crate::test_utils::find_edge_key;
    use crate::test_utils::unchanged_edges;
    use treetime_graph::key_map::NodeMap;
    use treetime_graph::keymap;

    use treetime_primitives::{AsciiChar, Seq};

    fn c(b: u8) -> AsciiChar {
      AsciiChar::from_byte_unchecked(b)
    }

    pub(super) fn sub(reff: u8, pos: usize, qry: u8) -> Sub {
      Sub::new(c(reff), pos, c(qry)).unwrap()
    }

    pub(super) fn total_subs(graph: &Graph, recon: &PartitionMarginalSparse) -> usize {
      graph
        .get_edges()
        .filter_map(|e| recon.obs_edges.get(e.key()))
        .map(|e| e.fitch_subs().len())
        .sum()
    }

    pub(super) fn reversion_present(graph: &Graph, recon: &PartitionMarginalSparse, needle: &Sub) -> bool {
      graph
        .get_edges()
        .filter_map(|e| recon.obs_edges.get(e.key()))
        .any(|e| e.fitch_subs().contains(needle))
    }

    pub(super) fn make_partition(
      graph: &Graph,
      names: &NodeNames,
      length: usize,
      edge_mutations: &[(&str, &str, Vec<Sub>)],
    ) -> (PartitionMarginalSparse, NodeMap<SparseNodeState>) {
      let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();

      let mut ref_seq: Seq = std::iter::repeat_with(|| c(b'A')).take(length).collect();
      for (_, _, subs) in edge_mutations {
        for s in subs {
          if s.pos() < length {
            ref_seq[s.pos()] = s.reff();
          }
        }
      }

      let mut obs_nodes = keymap! {};
      let mut node_states = keymap! {};
      for node in graph.get_nodes() {
        let key = node.key();
        obs_nodes.insert(key, SparseNodeObs::empty(&alphabet));
        node_states.insert(key, SparseNodeState::default());
      }

      let mut obs_edges = unchanged_edges(graph);
      for (source, target, subs) in edge_mutations {
        let edge_key =
          find_edge_key(graph, names, source, target).unwrap_or_else(|| panic!("edge {source}->{target} missing"));
        obs_edges.insert(edge_key, fitch_edge_obs(subs.clone()));
      }

      let partition = PartitionMarginalSparse {
        fold: FoldTolerance::default(),
        alphabet,
        length,
        total_length: length,
        root_sequence: ref_seq,
        obs_nodes,
        obs_edges,
        inheritance: Inheritance::ALL,
      };

      (partition, node_states)
    }
  }
}
