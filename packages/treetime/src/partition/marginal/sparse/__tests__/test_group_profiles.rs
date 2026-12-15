#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
  use crate::partition::marginal::sparse::message::{combine_messages, group_specs};
  use crate::partition::storage::sparse::{PartialGroup, SparseSeqDistribution};
  use crate::seq::composition::Composition;
  use crate::seq::mutation::Sub;
  use crate::test_utils::{
    NUC_ALPHABET, make_nonuniform_gtr, run_dense_marginal_with_newick, run_sparse_marginal_with_newick,
  };
  use eyre::Report;
  use itertools::Itertools;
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

    let expected = log_odds(dense.edges.forward[&edge].msg_to_child.dis.row(0));
    let actual = log_odds(aview1(
      sparse.edges.forward[&edge].msg_to_child.profile_at(0, state).unwrap(),
    ));

    pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-10);
    Ok(())
  }

  #[test]
  fn test_folding_uses_the_retained_group_profile() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("AAA")?;
    let mut message = SparseSeqDistribution::default();
    let mut group = PartialGroup {
      ranges: vec![(0, 3)],
      ..PartialGroup::default()
    };
    let default = [0.7, 0.1, 0.1, 0.1];
    let partial = [0.4, 0.2, 0.2, 0.2];
    for state in alphabet.canonical() {
      message.fixed.insert(state, 0, default.into_iter().collect());
      group
        .fixed
        .insert(state, usize::from(state == sequence[0]), partial.into_iter().collect());
    }
    message.partial = std::iter::once(group).collect();
    let mut events = CandidateSiteEvents::with_capacity(1, 2);
    for (pos, profile) in [default, partial].iter().enumerate() {
      events.insert(pos, SiteSlot::State, sequence[pos]);
      message.variable.insert(pos, sequence[pos], profile);
    }
    let messages = [&message];
    let result = combine_messages(
      &Composition::with_seq(sequence.as_slice(), alphabet),
      &messages,
      &events.finish(),
      alphabet,
      None,
      &sequence,
      group_specs(&messages, &[&[]], None, &[]),
    )?;
    assert!(result.variable.contains_key(0));
    assert!(!result.variable.contains_key(1));
    assert_eq!(result.fixed_at(1, sequence[1]).unwrap().count, 2);
    assert_eq!(result.fixed[sequence[0]].count, 0);
    Ok(())
  }

  #[test]
  fn test_reference_change_preserves_likelihood_and_root_mode() -> Result<(), Report> {
    let tree = "(A:0.12,B:0.1,C:0.09)root;";
    let data = ">A\nAANNAA\n>B\nAAAANA\n>C\nAAANAA\n";
    let parsed = nwk_read(tree.as_bytes())?;
    let graph = &parsed.graph;
    let (expected, mut sparse) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
    let root = graph.get_edges().next().unwrap().source();
    let mode = sparse.partition.root_sequence(&sparse.node_states, graph)?;
    let a = sparse.partition.root_sequence[0];
    let c = Seq::try_from_str("C")?[0];
    sparse.partition.root_sequence[0] = c;
    sparse
      .partition
      .obs_nodes
      .get_mut(root)
      .unwrap()
      .composition
      .add_sub(&Sub::new(a, 0_usize, c)?);
    for edge in sparse.partition.obs_edges.values_mut() {
      edge.set_fitch_subs(vec![Sub::new(c, 0_usize, a)?]);
    }
    let (updated, actual) =
      sparse.marginal_update(graph, &branch_lengths_or_zero(&parsed.branch_lengths), &NoopCancel)?;
    pretty_assert_abs_diff_eq!(expected, actual.value(), epsilon = 1e-10);
    assert_eq!(mode, updated.partition.root_sequence(&updated.node_states, graph)?);
    Ok(())
  }

  #[test]
  fn test_overlapping_missing_runs_in_wide_polytomy() -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let alignment = (0..24)
      .map(|i| {
        let sequence = (0..160)
          .map(|pos| match pos {
            p if (p + i * 3) % 67 < 31 => 'N',
            p if (p + i * 7) % 89 < 15 => '-',
            p if p == i * 4 => 'C',
            _ => 'A',
          })
          .collect::<String>();
        format!(">s{i}\n{sequence}\n")
      })
      .join("");
    let mut expected = None;
    for reverse in [false, true] {
      let children = (0..24)
        .map(|i| if reverse { 23 - i } else { i })
        .map(|i| format!("s{i}:0.12"))
        .join(",");
      let tree = format!("({children})root;");
      let (dense, _) = run_dense_marginal_with_newick(&tree, &alignment, &model)?;
      let (sparse, _) = run_sparse_marginal_with_newick(&tree, &alignment, &model)?;
      pretty_assert_abs_diff_eq!(dense, sparse, epsilon = 1e-8);
      pretty_assert_abs_diff_eq!(*expected.get_or_insert(sparse), sparse, epsilon = 1e-8);
    }
    Ok(())
  }
}
