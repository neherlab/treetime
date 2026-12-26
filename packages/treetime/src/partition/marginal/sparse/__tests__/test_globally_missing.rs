#[cfg(test)]
mod tests {
  use crate::partition::marginal::sparse::sequences::fitch_sequence;
  use crate::test_utils::{
    NUC_ALPHABET, make_nonuniform_gtr, profile_node_sequences, run_dense_marginal_with_newick, run_sparse_marginal,
    run_sparse_marginal_with_newick,
  };
  use eyre::Report;
  use itertools::Itertools;
  use maplit::btreemap;
  use pretty_assertions::assert_eq;
  use std::collections::BTreeMap;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::{o, pretty_assert_abs_diff_eq};

  #[test]
  fn test_no_data_sites_use_the_prior_on_demand() -> Result<(), Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(b"((A:0.1,B:0.2)X:0.1,(C:0.1,D:0.2)Y:0.3)R;".as_slice())?;
    let alignment = fasta_read(
      b">A\nAN-NCN\n>B\nGN-NCN\n>C\nAN-TC-\n>D\nAN-TG-\n".as_slice(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect_vec();
    let model = make_nonuniform_gtr()?;
    let pi = model.pi().to_vec();
    let (_, reconstruction) = run_sparse_marginal(&graph, &branch_lengths, &names, &alignment, model)?;
    let schedule = GraphSchedule::new(&graph)?;

    let mut entries = BTreeMap::new();
    for node in graph.get_nodes().filter(|node| !node.is_leaf()) {
      let state = &reconstruction.node_states[&node.key()];
      let sequence = fitch_sequence(&reconstruction.partition, &schedule, node.key())?;
      let mut listed = vec![];
      for pos in [1, 2, 3, 5] {
        if state.profile.variable.contains_key(pos) {
          listed.push(pos);
        }
      }
      let profile = reconstruction.posterior(&schedule, node.key());
      for pos in [1, 2, 5] {
        let posterior = profile
          .profile_at(pos, sequence[pos])
          .ok_or_else(|| eyre::eyre!("no posterior at site {pos}"))?;
        pretty_assert_abs_diff_eq!(pi.as_slice(), posterior, epsilon = 1e-12);
      }
      entries.insert(names[node.key()].to_owned(), listed);
    }

    assert_eq!(
      btreemap! {
        o!("R") => vec![],
        o!("X") => vec![],
        o!("Y") => vec![],
      },
      entries,
      "columns 1, 2 and 5 hold no data in any tip and take the equilibrium from a group at every node; column 3, without data below X only, needs no listed entry either"
    );
    Ok(())
  }

  #[test]
  fn test_missing_ranges_use_the_nearest_informative_ancestor_per_site() -> Result<(), Report> {
    let tree = "((((A:0.1,B:0.1)X:0,C:0.2)Y:0.4,D:0.1)Z:0.3,E:0.1)R;";
    let data = ">A\nNNNNN\n>B\nNNNNN\n>C\nANNNG\n>D\nACNNT\n>E\nACTNA\n";
    let model = make_nonuniform_gtr()?;
    let parsed = nwk_read(tree.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?;
    let (_, sparse) = run_sparse_marginal_with_newick(tree, data, &model)?;
    let (_, dense) = run_dense_marginal_with_newick(tree, data, &model)?;
    let labels = profile_node_sequences(&sparse.partition, &schedule, &sparse.node_states)?;
    let key = schedule
      .preorder()
      .iter()
      .copied()
      .find(|&key| parsed.names[key] == *"X")
      .unwrap();
    let stored = &sparse.node_states[&key].profile;
    assert_eq!(0, stored.variable.len());
    assert!(stored.partial.is_empty());
    assert!(stored.fixed.iter().all(|profile| profile.count == 0));
    let posterior = sparse.posterior(&schedule, key);
    for (pos, &label) in labels[&key].iter().enumerate() {
      let expected = dense.node_states[&key].profile.dis.row(pos);
      let actual = posterior.profile_at(pos, label).unwrap();
      pretty_assert_abs_diff_eq!(expected.as_slice().unwrap(), actual, epsilon = 1e-10);
    }
    Ok(())
  }

  #[test]
  fn test_identical_residues_below_a_gap_share_likelihoods() -> Result<(), Report> {
    let tree = "((A:0.1,(B:0.2,C:0.3)X:0.2)Y:0.25,D:0.4)R;";
    let run = "ACGT".repeat(256);
    let gap = "-".repeat(run.len());
    let data = format!(">A\n{gap}\n>B\n{run}\n>C\n{run}\n>D\n{gap}\n");
    let model = make_nonuniform_gtr()?;
    let (actual, sparse) = run_sparse_marginal_with_newick(tree, &data, &model)?;
    let (expected, _) = run_dense_marginal_with_newick(tree, &data, &model)?;
    pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-8);
    assert!(sparse.partition.obs_edges.values().any(|edge| !edge.indels.is_empty()));
    for node in sparse.node_states.values() {
      assert_eq!(0, node.profile.variable.len());
      assert!(node.map_changes.is_empty());
    }
    let graph = nwk_read(tree.as_bytes())?.graph;
    for (key, edge) in &sparse.edges.backward {
      assert_eq!(0, edge.msg_to_parent.variable.len());
      assert_eq!(0, edge.msg_from_child.variable.len());
      let forward = &sparse.edges.forward[&key];
      assert_eq!(0, forward.msg_to_child.variable.len());
      let mut pairs = 0;
      let covered =
        crate::partition::marginal::sparse::edge_profiles::visit_edge_profiles(edge, forward, |_| pairs += 1)?;
      assert!(pairs <= 4);
      let (_, child) = graph.edge_endpoints(key)?;
      let missing: usize = sparse.partition.obs_nodes[&child]
        .ranges
        .non_char
        .iter()
        .chain(&edge.origins)
        .map(|(start, end)| end - start)
        .sum();
      assert_eq!(run.len(), covered + missing);
    }
    Ok(())
  }
}
