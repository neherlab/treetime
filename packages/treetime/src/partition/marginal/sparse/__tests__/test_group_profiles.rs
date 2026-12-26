#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::topology::collapse::collapse_edge;
  use crate::optimize::topology::regraft::regraft_in_partitions;
  use crate::partition::history::History;
  use crate::partition::marginal::sparse::alignment_indels::sparse_alignment_groups;
  use crate::partition::marginal::sparse::attach::AttachLengths;
  use crate::partition::marginal::sparse::backward::leaf_message;
  use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
  use crate::partition::marginal::sparse::message::{combine_messages, group_specs};
  use crate::partition::marginal::sparse::walk::Regraft;
  use crate::partition::storage::sparse::{PartialGroup, SparseNodeObs, SparseSeqDistribution};
  use crate::seq::composition::Composition;
  use crate::seq::mutation::Sub;
  use crate::test_utils::{
    NUC_ALPHABET, find_edge_key, gen_alignment_with_indels, make_nonuniform_gtr, run_dense_marginal_with_newick,
    run_sparse_marginal_with_newick,
  };
  use eyre::Report;
  use itertools::Itertools;
  use ndarray::{ArrayView1, aview1};
  use proptest::prelude::{ProptestConfig, prop_assert_eq, proptest};
  use proptest::test_runner::RngSeed;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::Seq;
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[test]
  fn test_leaf_fixed_counts_exclude_resolved_and_unresolved_ambiguities() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let raw = Seq::try_from_str("ARRG")?;
    let resolved = Seq::try_from_str("AAGG")?;
    let mut obs = SparseNodeObs::new(&raw, alphabet);
    let before = leaf_message(&obs, alphabet)?;
    obs.composition = Composition::with_seq(&resolved, alphabet);
    obs.fitch.chosen_state.extend([(1, resolved[1]), (2, resolved[2])]);
    let after = leaf_message(&obs, alphabet)?;
    for message in [before, after] {
      assert_eq!(2, message.variable.len());
      assert_eq!(1, message.fixed[raw[0]].count);
      assert_eq!(1, message.fixed[raw[3]].count);
    }
    Ok(())
  }

  #[test]
  fn test_regraft_and_collapse_count_a_replaced_site_once() -> Result<(), Report> {
    let tree = "(((t9:0.01,t5:0.01)X:0.01,t8:0.01)Y:0.01,t10:0.01,t11:0.01)R;";
    let data = ">t8\nAAAA\n>t5\nANTA\n>t9\nATAA\n>t10\nAAAA\n>t11\nA-AA\n";
    let model = make_nonuniform_gtr()?;
    let (_, mut sparse) = run_sparse_marginal_with_newick(tree, data, &model)?;
    let mut parsed = nwk_read(tree.as_bytes())?;
    let graph = &mut parsed.graph;
    let edge = |a, b| find_edge_key(graph, &parsed.names, a, b).unwrap();
    let pruned = edge("Y", "X");
    let collapsed = edge("R", "Y");
    let placement = Regraft {
      edge: edge("R", "t11"),
      radius: 1,
      lengths: AttachLengths {
        to_parent: 0.005,
        to_child: 0.005,
        to_subtree: 0.01,
      },
      log_lh: 0.0,
    };
    let mut lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let parts = std::slice::from_mut(&mut sparse);
    let groups = sparse_alignment_groups(parts)?;
    regraft_in_partitions(graph, parts, &groups, &mut lengths, pruned, &placement)?;
    let mut lengths = lengths.iter().map(|(edge, &length)| (edge, Some(length))).collect();
    collapse_edge(graph, parts, &groups, collapsed, &mut lengths)?;
    graph.build()?;
    let new_edge = find_edge_key(graph, &parsed.names, "R", "X").unwrap();
    let merged = &sparse.partition.obs_edges[&new_edge];
    assert!(merged.indels.is_empty());
    let bases = Seq::try_from_str("AT")?;
    let expected = [Sub::new(bases[0], 1_usize, bases[1])?];
    assert_eq!(expected.as_slice(), merged.fitch_subs());
    let (sparse, actual) = sparse.marginal_update(graph, &branch_lengths_or_zero(&lengths), &NoopCancel)?;
    let (expanded, grouped) = helpers::edge_pairs(graph, &sparse, 0)?;
    assert_eq!(expanded, grouped);
    let rebuilt = "((t9:0.01,t5:0.01)X:0.015,t8:0.02,t10:0.01,t11:0.01)R;";
    let (expected, _) = run_dense_marginal_with_newick(rebuilt, data, &model)?;
    pretty_assert_abs_diff_eq!(expected, actual.value(), epsilon = 1e-12);
    Ok(())
  }

  #[test]
  fn test_outside_profiles_cover_only_unlisted_missing_sites() {
    use crate::partition::marginal::sparse::forward::outside_at_missing;
    use crate::partition::storage::sparse::SparseNodeState;
    use crate::partition::storage::var_pos_map::VarPosMap;

    let state = NUC_ALPHABET.unknown();
    let mut parent = SparseNodeState::default();
    let mut listed = VarPosMap::default();
    for pos in [1, 2, 3, 5] {
      parent.profile.variable.insert(pos, state, &[0.9, 0.1]);
    }
    for pos in [2, 3, 7] {
      parent.outside.variable.insert(pos, state, &[0.2, 0.8]);
    }
    for pos in [2, 8] {
      listed.insert(pos, state, &[0.5, 0.5]);
    }
    let outside = outside_at_missing(&parent, &[(1, 5), (6, 10)], &listed);
    assert_eq!(&[1, 3, 7], outside.variable.keys().copied().collect_vec().as_slice());
    assert_eq!(&[0.9, 0.1], outside.variable.get(3).unwrap().dis);
    assert_eq!(&[0.2, 0.8], outside.variable.get(7).unwrap().dis);
    assert_eq!(1, outside.groups.len());
    assert_eq!(&[(4, 5), (6, 7), (9, 10)], &*outside.groups[0].ranges);
  }

  #[test]
  fn test_group_profiles_share_ranges_but_keep_independent_probabilities() {
    let state = NUC_ALPHABET.unknown();
    let mut group = PartialGroup {
      ranges: [(1, 3), (5, 8)].into(),
      ..PartialGroup::default()
    };
    group.fixed.insert(state, 5, [0.25, 0.75].into_iter().collect());
    let groups: crate::partition::storage::sparse::PartialGroups = std::iter::once(group).collect();
    let mapped = groups.map_dis(|p| p.iter().rev().copied().collect());
    assert!(std::sync::Arc::ptr_eq(&groups[0].ranges, &mapped[0].ranges));
    assert_eq!(None, mapped.group_at(4));
    assert_eq!(Some(0), mapped.group_at(6));
    assert_eq!(&[0.25, 0.75], groups[0].fixed[state].dis.as_slice());
    assert_eq!(&[0.75, 0.25], mapped[0].fixed[state].dis.as_slice());
  }

  #[test]
  fn test_folding_uses_the_retained_group_profile() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("AAA")?;
    let mut message = SparseSeqDistribution::default();
    let mut group = PartialGroup {
      ranges: [(0, 3)].into(),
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
    assert_eq!(2, result.fixed_at(1, sequence[1]).unwrap().count);
    assert_eq!(0, result.fixed[sequence[0]].count);
    Ok(())
  }

  #[test]
  fn test_reference_change_preserves_likelihood_and_resolved_history() -> Result<(), Report> {
    let tree = "(A:0.12,B:0.1,C:0.09)root;";
    let data = ">A\nAANNAA\n>B\nAAAANA\n>C\nAAANAA\n";
    let parsed = nwk_read(tree.as_bytes())?;
    let graph = &parsed.graph;
    let (expected, mut sparse) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
    let root = graph.get_edges().next().unwrap().source();
    let schedule = GraphSchedule::new(graph)?;
    let history = History::Marginal(&sparse);
    let calls = schedule
      .preorder()
      .iter()
      .map(|&key| history.sequence(&schedule, key, true))
      .collect::<Result<Vec<_>, _>>()?;
    let estimates = sparse.edges.estimates.clone();
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let counts = sparse.transition_counts(graph, &lengths)?;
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
    let (updated, actual) = sparse.marginal_update(graph, &lengths, &NoopCancel)?;
    pretty_assert_abs_diff_eq!(expected, actual.value(), epsilon = 1e-10);
    let history = History::Marginal(&updated);
    for (&key, expected) in schedule.preorder().iter().zip(calls) {
      assert_eq!(expected, history.sequence(&schedule, key, true)?);
    }
    for (key, subs) in &estimates {
      assert_eq!(subs.as_slice(), history.edge(key)?.subs);
    }
    let changed = updated.transition_counts(graph, &lengths)?;
    let before = counts.nij.iter().chain(&counts.Ti).chain(&counts.root_state);
    let after = changed.nij.iter().chain(&changed.Ti).chain(&changed.root_state);
    for (&a, &b) in before.zip_eq(after) {
      pretty_assert_abs_diff_eq!(a, b, epsilon = 1e-10);
    }
    Ok(())
  }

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

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 64,
      rng_seed: RngSeed::Fixed(20_261_221),
      ..ProptestConfig::default()
    })]

    #[test]
    fn test_prop_edge_profile_pairs_match_site_expansion(seqs in gen_alignment_with_indels()) {
      let (expected, actual) = helpers::built_tree_edge_pairs(&seqs).unwrap();

      prop_assert_eq!(expected, actual);
    }
  }

  mod helpers {
    use crate::branch_lengths::branch_lengths_or_zero;
    use crate::cancel::NoopCancel;
    use crate::partition::marginal::reconstruction::SparseReconstruction;
    use crate::partition::marginal::sparse::edge_profiles::visit_edge_profiles;
    use crate::partition::marginal::sparse::path_states::{PathStates, states_at};
    use crate::test_utils::{BuiltPartitions, built_partitions, make_nonuniform_gtr};
    use eyre::Report;
    use itertools::{Itertools, izip};
    use std::collections::BTreeMap;
    use treetime_graph::edge::GraphEdgeKey;
    use treetime_graph::graph::Graph;
    use treetime_graph::schedule::GraphSchedule;
    use treetime_primitives::Seq;
    use treetime_utils::interval::range::range_contains;

    pub(super) type EdgePairs = BTreeMap<(usize, GraphEdgeKey), BTreeMap<ProfilePair, usize>>;

    type ProfilePair = (Option<Vec<u64>>, Option<Vec<u64>>);

    pub(super) fn built_tree_edge_pairs(seqs: &[Seq]) -> Result<(EdgePairs, EdgePairs), Report> {
      let names = (0..seqs.len()).map(|sample| format!("s{sample}")).collect_vec();
      let BuiltPartitions {
        tree,
        from_alignment,
        from_samples,
      } = built_partitions(&names, seqs)?;
      let lengths = branch_lengths_or_zero(&tree.branch_lengths);
      let mut expected = EdgePairs::new();
      let mut actual = EdgePairs::new();
      for (source, fitch) in [from_alignment, from_samples].into_iter().enumerate() {
        let (partition, node_states) = fitch.into_marginal_sparse(&tree.graph)?;
        let (sparse, _) = SparseReconstruction::seeded(partition, make_nonuniform_gtr()?, node_states)
          .marginal_update(&tree.graph, &lengths, &NoopCancel)?;
        let (expanded, visited) = edge_pairs(&tree.graph, &sparse, source)?;
        expected.extend(expanded);
        actual.extend(visited);
      }
      Ok((expected, actual))
    }

    pub(super) fn edge_pairs(
      graph: &Graph,
      sparse: &SparseReconstruction,
      source: usize,
    ) -> Result<(EdgePairs, EdgePairs), Report> {
      let schedule = GraphSchedule::new(graph)?;
      let states = PathStates::new(&sparse.partition, &schedule)?;
      let whole = [(0, sparse.partition.length)];
      let mut expanded = EdgePairs::new();
      let mut visited = EdgePairs::new();
      for edge in graph.get_edges() {
        let key = edge.key();
        let backward = &sparse.edges.backward[&key];
        let forward = &sparse.edges.forward[&key];
        let parent = states_at(&states.node(edge.source()), &whole);
        let child = states_at(&states.node(edge.target()), &whole);
        let sites = expanded.entry((source, key)).or_default();
        for ((pos, parent_state), (_, child_state)) in izip!(parent, child) {
          if !range_contains(&backward.child_no_data, pos) {
            let outside = forward.msg_to_child.profile_at(pos, parent_state).map(bits);
            let subtree = backward.msg_to_parent.profile_at(pos, child_state).map(bits);
            *sites.entry((outside, subtree)).or_default() += 1;
          }
        }
        let pairs = visited.entry((source, key)).or_default();
        visit_edge_profiles(backward, forward, &sparse.partition.obs_edges[&key], |pair| {
          *pairs
            .entry((Some(bits(pair.outside)), Some(bits(pair.subtree))))
            .or_default() += pair.count;
        })?;
      }
      Ok((expanded, visited))
    }

    fn bits(profile: &[f64]) -> Vec<u64> {
      profile.iter().map(|p| p.to_bits()).collect()
    }
  }
}
