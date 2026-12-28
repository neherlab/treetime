#[cfg(test)]
mod tests {
  use crate::partition::marginal::sparse::sequences::fitch_sequence;
  use crate::test_utils::{NUC_ALPHABET, make_nonuniform_gtr, run_sparse_marginal};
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
  fn test_internal_profiles_keep_entries_only_at_clade_level_no_data_sites() -> Result<(), Report> {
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
      let state = reconstruction.node_posterior(&schedule, node.key())?;
      let sequence = fitch_sequence(&reconstruction.partition, &schedule, node.key())?;
      let mut listed = vec![];
      for pos in [1, 2, 3, 5] {
        if state.node.profile.variable.contains_key(pos) || state.missing.variable.contains_key(pos) {
          listed.push(pos);
        }
      }
      for pos in [1, 2, 5] {
        let posterior = state
          .posterior_at(pos, sequence[pos])
          .ok_or_else(|| eyre::eyre!("no posterior at site {pos}"))?;
        pretty_assert_abs_diff_eq!(pi.as_slice(), posterior.dis, epsilon = 1e-12);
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

  /// Shared rows where the subtree of the child has no data keep the number of reference positions they stand for,
  /// down to the leaves of an unobserved clade.
  #[test]
  fn test_rows_without_child_data_keep_their_reference_counts() -> Result<(), Report> {
    use crate::test_utils::run_sparse_marginal_with_newick;
    use treetime_utils::interval::range::range_contains;

    let tree = "((A:0.1,B:0.2)X:0.1,(C:0.1,D:0.2)Y:0.3)R;";
    let unobserved = "N".repeat(40);
    let alignment = format!(
      ">A\n{a}\n>B\n{a}\n>C\nCCCCCCCCCC{unobserved}\n>D\nCCCCCCCCCC{unobserved}\n",
      a = "A".repeat(50)
    );
    let (_, reconstruction) = run_sparse_marginal_with_newick(tree, &alignment, &make_nonuniform_gtr()?)?;
    let parsed = nwk_read(tree.as_bytes())?;

    let mut counts = BTreeMap::new();
    for edge in parsed.graph.get_edges() {
      let no_data = &reconstruction.edges.backward[&edge.key()].child_no_data;
      let message = &reconstruction.edges.forward[&edge.key()].msg_to_child;
      let shared: usize = message
        .shared
        .ranged
        .tables()
        .iter()
        .filter(|table| range_contains(no_data, table.ranges[0].0))
        .flat_map(|table| table.profiles.iter())
        .map(|profile| profile.count)
        .sum();
      let listed = message
        .variable
        .keys()
        .filter(|&&pos| range_contains(no_data, pos))
        .count();
      counts.insert(parsed.names[edge.target()].to_owned(), shared + listed);
    }

    assert_eq!(
      btreemap! {
        o!("A") => 0,
        o!("B") => 0,
        o!("C") => 40,
        o!("D") => 40,
        o!("X") => 0,
        o!("Y") => 40,
      },
      counts
    );
    Ok(())
  }
}
