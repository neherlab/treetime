#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::test_utils::{nuc_records, run_dense_marginal_with_total_length, run_sparse_marginal_with_total_length};

  use crate::partition::marginal::sparse::path_states::PathStates;
  use crate::partition::marginal::sparse::placement::{Lengths, Walk};
  use eyre::Report;
  use std::collections::BTreeMap;
  use std::fmt::Write;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;
  use treetime_utils::pretty_assert_relative_eq;

  const TREE: &str = "(((A:0.001,B:0.002)n1:0.001,C:0.003)n2:0.002,(D:0.001,(E:0.002,F:0.001)n3:0.001)n4:0.002)root;";

  const ROOTED_AT_A: &str =
    "(A:0.0005,(B:0.002,(C:0.003,(D:0.001,(E:0.002,F:0.001)n3:0.001)n4:0.004)n2:0.001)n1:0.0005)root;";

  fn explicit_rows_and_log_lh(gapped: &[&str], run: usize) -> Result<(usize, f64, f64), Report> {
    explicit_rows_and_log_lh_on(TREE, gapped, run)
  }

  fn explicit_rows_and_log_lh_on(tree: &str, gapped: &[&str], run: usize) -> Result<(usize, f64, f64), Report> {
    let n_sites = run + 20;
    let base: Vec<u8> = (0..n_sites).map(|i| b"ACGT"[(i * 7 + i.div_euclid(3)) % 4]).collect();
    let mut fasta = String::new();
    for name in ["A", "B", "C", "D", "E", "F"] {
      let mut seq = base.clone();
      if gapped.contains(&name) {
        seq[10..10 + run].fill(b'-');
      }
      if name == "E" {
        seq[3] = b'T';
      }
      writeln!(fasta, ">{name}\n{}", String::from_utf8(seq)?)?;
    }
    let parsed = nwk_read(tree.as_bytes())?;
    let records = nuc_records(&fasta)?;
    let (log_lh, result) = run_sparse_marginal_with_total_length(
      &parsed.graph,
      &parsed.branch_lengths,
      &parsed.names,
      &records,
      jc69(JC69Params::default())?,
      FoldTolerance::EXACT,
      Some(30_000),
    )?;
    let (dense_log_lh, _) = run_dense_marginal_with_total_length(
      &parsed.graph,
      &parsed.branch_lengths,
      &parsed.names,
      &records,
      jc69(JC69Params::default())?,
      Some(30_000),
    )?;
    let explicit = result
      .edges
      .backward
      .values()
      .map(|edge| edge.msg_to_parent.variable.len())
      .chain(
        result
          .edges
          .forward
          .values()
          .map(|edge| edge.msg_to_child.variable.len()),
      )
      .chain(result.node_states.values().map(|node| node.profile.variable.len()))
      .sum();
    Ok((explicit, log_lh, dense_log_lh))
  }

  #[test]
  fn test_run_gapped_by_a_deletion_with_data_below_stays_ranged() -> Result<(), Report> {
    let gapped = ["B", "C"];
    let (short, short_lh, short_dense) = explicit_rows_and_log_lh(&gapped, 20)?;
    let (long, long_lh, long_dense) = explicit_rows_and_log_lh(&gapped, 400)?;
    pretty_assert_relative_eq!(short_lh, short_dense, max_relative = 1e-10);
    pretty_assert_relative_eq!(long_lh, long_dense, max_relative = 1e-10);
    assert_eq!(short, long);
    Ok(())
  }

  #[test]
  fn test_insertion_stays_ranged_whichever_side_the_root_is_on() -> Result<(), Report> {
    let gapped = ["B", "C", "D", "E", "F"];
    let mut by_root = vec![];
    for tree in [TREE, ROOTED_AT_A] {
      let (short, short_lh, short_dense) = explicit_rows_and_log_lh_on(tree, &gapped, 20)?;
      let (long, long_lh, long_dense) = explicit_rows_and_log_lh_on(tree, &gapped, 400)?;
      pretty_assert_relative_eq!(short_lh, short_dense, max_relative = 1e-10);
      pretty_assert_relative_eq!(long_lh, long_dense, max_relative = 1e-10);
      assert_eq!(short, long);
      by_root.push(long_lh);
    }
    pretty_assert_relative_eq!(by_root[0], by_root[1], max_relative = 1e-10);
    Ok(())
  }

  fn walk_costs_by_name(tree: &str) -> Result<BTreeMap<String, (usize, [u64; 3])>, Report> {
    let fasta = ">A\nCCAACAAAAAAAAAAGGTTT\n>B\nAAAACTTTTTTTTTTGGTTT\n>C\nAAAAA----------GTTTT\n>D\nAAACC----------TGGGG\n>E\nCCACC----------TGGTT\n>F\nACACA----------GGTTG\n";
    let parsed = nwk_read(tree.as_bytes())?;
    let (_, recon) = run_sparse_marginal_with_total_length(
      &parsed.graph,
      &parsed.branch_lengths,
      &parsed.names,
      &nuc_records(fasta)?,
      jc69(JC69Params::default())?,
      FoldTolerance::EXACT,
      None,
    )?;
    let lengths: EdgeMap<f64> = parsed
      .branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let schedule = GraphSchedule::new(&parsed.graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    let mut costs = BTreeMap::new();
    for edge in parsed.graph.get_edges() {
      let (_, subtree) = parsed.graph.edge_endpoints(edge.key())?;
      let walk = Walk {
        graph: &parsed.graph,
        partition: &recon.partition,
        states: &states,
        gtr: &recon.gtr,
        lengths: &lengths,
        backward: &recon.edges.backward,
        forward: &recon.edges.forward,
        pruned: edge.key(),
      };
      for place in walk.scores(usize::MAX)? {
        let (_, target) = parsed.graph.edge_endpoints(place.target)?;
        let Lengths { above, below, pendant } = place.lengths;
        costs.insert(
          format!("{} -> {}", &parsed.names[subtree], &parsed.names[target]),
          (place.cost, [above.to_bits(), below.to_bits(), pendant.to_bits()]),
        );
      }
    }
    Ok(costs)
  }

  #[test]
  fn test_parsimony_costs_do_not_depend_on_which_insertion_keys_the_rows() -> Result<(), Report> {
    let first = walk_costs_by_name("((A:0.01,B:0.01,C:0.01)X:0.01,(D:0.01,E:0.01)Z:0.01,F:0.01)Y;")?;
    let permuted = walk_costs_by_name("(F:0.01,(E:0.01,D:0.01)Z:0.01,(C:0.01,B:0.01,A:0.01)X:0.01)Y;")?;
    assert!(!first.is_empty());
    assert_eq!(first, permuted);
    Ok(())
  }
}
