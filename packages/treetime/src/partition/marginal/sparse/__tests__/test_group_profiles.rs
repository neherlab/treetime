#[cfg(test)]
mod tests {
  use crate::test_utils::{make_nonuniform_gtr, run_dense_marginal_with_newick, run_sparse_marginal_with_newick};
  use eyre::Report;
  use ndarray::{ArrayView1, aview1};
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::Seq;
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[test]
  fn test_missing_sibling_outside_odds() -> Result<(), Report> {
    let tree = "(A:0.00001,B:0.00001,C:0.00001,D:0.1)root;";
    let rest = "A".repeat(255);
    let data = format!(">A\nA{rest}\n>B\nA{rest}\n>C\nA{rest}\n>D\nN{rest}\n");
    let model = make_nonuniform_gtr()?;
    let (_, dense) = run_dense_marginal_with_newick(tree, &data, &model)?;
    let (_, sparse) = run_sparse_marginal_with_newick(tree, &data, &model)?;
    let parsed = nwk_read(tree.as_bytes())?;
    let edge = parsed
      .graph
      .get_edges()
      .find(|edge| parsed.names[edge.target()] == *"A")
      .unwrap()
      .key();
    let state = Seq::try_from_str("A")?[0];
    let log_odds = |profile: ArrayView1<'_, f64>| profile.mapv(|p| (p / profile[0]).ln());

    let message = &sparse.edges.forward[&edge].msg_to_child;
    let expected = log_odds(dense.edges.forward[&edge].msg_to_child.dis.row(0));
    let actual = log_odds(aview1(
      message
        .variable
        .get(0)
        .map_or(message.fixed[state].dis.as_slice(), |site| site.dis),
    ));

    pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-10);
    Ok(())
  }
}
