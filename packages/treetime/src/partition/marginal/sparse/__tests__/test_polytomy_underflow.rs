#[cfg(test)]
mod tests {
  use crate::gtr::gtr::{GTR, Mu};
  use crate::make_report;
  use crate::test_utils::{NUC_ALPHABET, make_nonuniform_gtr, nuc_records, run_dense_marginal, run_sparse_marginal};
  use eyre::Report;
  use itertools::Itertools;
  use ndarray::array;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_utils::pretty_assert_map_abs_diff_eq;

  /// Children on each side of the polytomy. With branches of 0.1, the evidence of one block alone outweighs the other
  /// state by far more than a double can represent, so only a product of both blocks keeps the two states.
  const BLOCK: usize = 256;

  #[derive(Clone, Copy, Debug)]
  enum Order {
    TargetBetweenBlocks,
    TargetBetweenBlocksReversed,
    TargetFirst,
    TargetLast,
    Interleaved,
  }

  /// The leaves of the star in order: `a*` observe A, `c*` observe C at the first site, and the target `t` is unknown
  /// there.
  fn leaves(order: Order) -> Vec<String> {
    let a = (0..BLOCK).map(|i| format!("a{i}")).collect_vec();
    let c = (0..BLOCK).map(|i| format!("c{i}")).collect_vec();
    let t = vec!["t".to_owned()];
    match order {
      Order::TargetBetweenBlocks => [a, t, c].concat(),
      Order::TargetBetweenBlocksReversed => [c, t, a].concat(),
      Order::TargetFirst => [t, a, c].concat(),
      Order::TargetLast => [a, c, t].concat(),
      Order::Interleaved => {
        let mut leaves = a.into_iter().interleave(c).collect_vec();
        leaves.insert(BLOCK, "t".to_owned());
        leaves
      },
    }
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::target_between_blocks(          Order::TargetBetweenBlocks)]
  #[case::target_between_blocks_reversed( Order::TargetBetweenBlocksReversed)]
  #[case::target_first(                   Order::TargetFirst)]
  #[case::target_last(                    Order::TargetLast)]
  #[case::interleaved(                    Order::Interleaved)]
  #[trace]
  fn test_polytomy_with_opposing_blocks_matches_dense(#[case] order: Order) -> Result<(), Report> {
    let leaves = leaves(order);
    let newick = format!("({})root;", leaves.iter().map(|name| format!("{name}:0.1")).join(","));
    let fasta = leaves
      .iter()
      .map(|name| {
        let first = match name.as_bytes()[0] {
          b'a' => 'A',
          b'c' => 'C',
          _ => 'N',
        };
        format!(">{name}\n{first}G\n")
      })
      .join("");
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let records = nuc_records(&fasta)?;
    let (dense_log_lh, dense) = run_dense_marginal(&graph, &branch_lengths, &names, &records, make_nonuniform_gtr()?)?;
    let (sparse_log_lh, sparse) =
      run_sparse_marginal(&graph, &branch_lengths, &names, &records, make_nonuniform_gtr()?)?;

    let graph = &graph;
    let schedule = GraphSchedule::new(graph)?;
    let sequences = sparse.fitch_sequences(graph)?;
    let mut expected = BTreeMap::from([("log_lh".to_owned(), dense_log_lh)]);
    let mut actual = BTreeMap::from([("log_lh".to_owned(), sparse_log_lh)]);
    for node in graph.get_nodes() {
      let key = node.key();
      let posterior = sparse.node_posterior(&schedule, key)?;
      let row = posterior
        .posterior_at(0, sequences[&key][0])
        .ok_or_else(|| make_report!("Node {key} has no posterior at the first site"))?;
      for (state, &p) in row.dis.iter().enumerate() {
        let name = format!("node {key} state {state}");
        expected.insert(name.clone(), dense.node_states[&key].profile.dis[[0, state]]);
        actual.insert(name, p);
      }
    }
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    Ok(())
  }

  /// Without substitutions, every propagated child message is zero in all states but the observed one, so the product
  /// of all messages at the star is zero there too. Dividing one child out of that product must still recover the
  /// product of the others. The ambiguous leaf gives the first site a row of its own at the star.
  #[test]
  fn test_polytomy_without_substitutions_matches_dense() -> Result<(), Report> {
    let leaves = ["a0", "a1", "a2", "a3", "r"];
    let newick = format!("({})root;", leaves.iter().map(|name| format!("{name}:0.1")).join(","));
    let fasta = leaves
      .iter()
      .map(|&name| format!(">{name}\n{}G\n", if name == "r" { 'R' } else { 'A' }))
      .join("");
    let gtr = || {
      GTR::builder()
        .n_states(NUC_ALPHABET.n_canonical())
        .mu(Mu::Normalized(0.0))
        .pi(array![0.2, 0.3, 0.15, 0.35])
        .build()
    };
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let records = nuc_records(&fasta)?;
    let (dense_log_lh, dense) = run_dense_marginal(&graph, &branch_lengths, &names, &records, gtr()?)?;
    let (sparse_log_lh, sparse) = run_sparse_marginal(&graph, &branch_lengths, &names, &records, gtr()?)?;

    let schedule = GraphSchedule::new(&graph)?;
    let sequences = sparse.fitch_sequences(&graph)?;
    let mut expected = BTreeMap::from([("log_lh".to_owned(), dense_log_lh)]);
    let mut actual = BTreeMap::from([("log_lh".to_owned(), sparse_log_lh)]);
    for node in graph.get_nodes() {
      let key = node.key();
      let posterior = sparse.node_posterior(&schedule, key)?;
      for pos in 0..2 {
        let row = posterior
          .posterior_at(pos, sequences[&key][pos])
          .ok_or_else(|| make_report!("Node {key} has no posterior at site {pos}"))?;
        for (state, &p) in row.dis.iter().enumerate() {
          let name = format!("node {key} site {pos} state {state}");
          expected.insert(name.clone(), dense.node_states[&key].profile.dis[[pos, state]]);
          actual.insert(name, p);
        }
      }
    }
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    Ok(())
  }
}
