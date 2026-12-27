#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::partition::history::History;
  use crate::partition::marginal::sparse::backward::leaf_message;
  use crate::partition::marginal::sparse::candidate_sites::{Candidate, CandidateSites};
  use crate::partition::marginal::sparse::layout::{Layout, counted_groups, group_specs};
  use crate::partition::marginal::sparse::message::combine_messages;
  use crate::partition::marginal::sparse::path_states::count_states;

  use crate::partition::storage::sparse::{PartialGroup, SparseNodeObs, SparseSeqDistribution};
  use crate::seq::mutation::Sub;
  use crate::test_utils::{
    NUC_ALPHABET, gen_alignment_with_indels, make_nonuniform_gtr, run_dense_marginal_with_newick,
    run_sparse_marginal_with_newick,
  };
  use eyre::Report;
  use itertools::Itertools;
  use ndarray::{ArrayView1, aview1};
  use proptest::prelude::{ProptestConfig, prop_assert_eq, proptest};
  use proptest::test_runner::RngSeed;
  use std::sync::Arc;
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
    let covered = |seq: &Seq| count_states(alphabet, seq, &[(0, seq.len())], &[]);
    let before = leaf_message(&obs, alphabet, &covered(&raw))?;
    obs.fitch.chosen_state.extend([(1, resolved[1]), (2, resolved[2])]);
    let after = leaf_message(&obs, alphabet, &covered(&resolved))?;
    for message in [before, after] {
      assert_eq!(2, message.variable.len());
      assert_eq!(1, message.fixed[raw[0]].count);
      assert_eq!(1, message.fixed[raw[3]].count);
    }
    Ok(())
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
    let mapped = groups.map_fixed(|group| group.fixed.map_dis(|p| p.iter().rev().copied().collect()));
    assert!(Arc::ptr_eq(&groups[0].ranges, &mapped[0].ranges));
    assert_eq!(None, mapped.group_at(4));
    assert_eq!(Some(0), mapped.group_at(6));
    assert_eq!(&[0.25, 0.75], groups[0].fixed[state].dis.as_slice());
    assert_eq!(&[0.75, 0.25], mapped[0].fixed[state].dis.as_slice());
  }

  #[test]
  fn propagation_preserves_only_wholly_independent_groups() {
    use crate::partition::marginal::sparse::message::propagate_inherited;
    let state = NUC_ALPHABET.unknown();
    let mut group = PartialGroup {
      ranges: [(1, 3), (5, 8)].into(),
      ..PartialGroup::default()
    };
    group.fixed.insert(state, 5, [0.25, 0.75].into_iter().collect());
    let message = SparseSeqDistribution {
      partial: std::iter::once(group).collect(),
      ..SparseSeqDistribution::default()
    };
    assert_eq!(
      message.partial.spans(2, 7).collect_vec(),
      vec![(2, 3, Some(0)), (3, 5, None), (5, 7, Some(0))]
    );
    let swap = ndarray::array![[0.0, 1.0], [1.0, 0.0]];
    for (end, expected) in [(7, [0.75, 0.25]), (8, [0.25, 0.75])] {
      let propagated = propagate_inherited(&swap, &message, &[(1, 3), (5, end)]);
      assert_eq!(expected, propagated.partial[0].fixed[state].dis.as_slice());
    }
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
    for (pos, profile) in [default, partial].iter().enumerate() {
      message.variable.insert(pos, sequence[pos], profile);
    }
    let messages = [&message];
    let sites = CandidateSites::from_sorted(1, (0..2).map(|pos| Candidate::explicit(pos, sequence[pos], 0)));
    let groups = counted_groups(group_specs(&messages, &[&[]], &[]), &sites, &sequence, alphabet);
    let covered = count_states(alphabet, &sequence, &[(0, sequence.len())], &[]);
    let layout = Layout::new(alphabet, &covered, &sites, groups)?;
    let result = combine_messages(&messages, alphabet, None, layout)?;
    assert!(result.variable.contains_key(0));
    assert!(!result.variable.contains_key(1));
    assert_eq!(2, result.fixed_at(1, sequence[1]).unwrap().count);
    assert_eq!(0, result.fixed[sequence[0]].count);
    Ok(())
  }

  #[test]
  fn folding_preserves_each_rows_normalization() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("AAAAAAAAAA")?;
    let a = sequence[0];
    let covered = count_states(alphabet, &sequence, &[(0, 10)], &[]);
    // The ten A sites have scales 2 (six default), 3 (three partial)
    // and 5 (one explicit). Unused residues have impossible profiles.
    for retain in [true, false] {
      let mut message = SparseSeqDistribution::default();
      let mut group = PartialGroup {
        ranges: [(2, 6)].into(),
        ..PartialGroup::default()
      };
      let mut default = [0.0; 4];
      default[0] = 2.0;
      let mut partial = [0.0; 4];
      partial[usize::from(retain)] = 3.0;
      for state in alphabet.canonical() {
        let weight = usize::from(state == a);
        message.fixed.insert(
          state,
          6 * weight,
          default.iter().map(|x| if state == a { *x } else { 0.0 }).collect(),
        );
        group.fixed.insert(
          state,
          3 * weight,
          partial.iter().map(|x| if state == a { *x } else { 0.0 }).collect(),
        );
      }
      message.partial = std::iter::once(group).collect();
      let mut explicit = [0.0; 4];
      explicit[usize::from(retain)] = 5.0;
      message.variable.insert(3, a, &explicit);
      let sites = CandidateSites::from_sorted(1, std::iter::once(Candidate::explicit(3, a, 0)));
      let messages = [&message];
      let groups = counted_groups(group_specs(&messages, &[&[]], &[]), &sites, &sequence, alphabet);
      let layout = Layout::new(alphabet, &covered, &sites, groups)?;
      let result = combine_messages(&messages, alphabet, None, layout)?;
      let expected = 6.0 * 2.0_f64.ln() + 3.0 * 3.0_f64.ln() + 5.0_f64.ln();
      pretty_assert_abs_diff_eq!(expected, result.log_lh.value(), epsilon = 1e-12);
      assert_eq!(result.variable.len(), 0);
      assert_eq!(result.partial.len(), usize::from(retain));
      assert_eq!(result.fixed[a].count, if retain { 6 } else { 10 });
      if retain {
        assert_eq!(result.partial[0].fixed[a].count, 4);
      }
    }
    Ok(())
  }

  #[test]
  fn missing_factor_can_remove_an_impossible_default() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("A")?;
    let covered = count_states(alphabet, &sequence, &[(0, 1)], &[]);
    let sites = CandidateSites::from_sorted(3, std::iter::empty());
    // One missing factor out of three selects the shortcut for finite
    // products. An impossible factor requires rebuilding the product.
    for value in [0.0, 0.5] {
      let mut first = SparseSeqDistribution::default();
      let mut other = SparseSeqDistribution::default();
      for state in alphabet.canonical() {
        first.fixed.insert(state, 0, [value; 4].into_iter().collect());
        other.fixed.insert(
          state,
          usize::from(state == sequence[0]),
          [0.1, 0.2, 0.3, 0.4].into_iter().collect(),
        );
      }
      let messages = [&first, &other, &other];
      let missing = [&[(0, 1)][..], &[], &[]];
      let groups = counted_groups(group_specs(&messages, &missing, &[]), &sites, &sequence, alphabet);
      let layout = Layout::new(alphabet, &covered, &sites, groups)?;
      let result = combine_messages(&messages, alphabet, None, layout)?;
      pretty_assert_abs_diff_eq!(result.log_lh.value(), 0.3_f64.ln(), epsilon = 1e-12);
      let profile = result.fixed_at(0, sequence[0]).unwrap();
      assert_eq!(profile.count, 1);
      pretty_assert_abs_diff_eq!(profile.dis[3], 0.16 / 0.3, epsilon = 1e-12);
    }
    Ok(())
  }

  #[test]
  fn layout_rejects_overcounted_candidates_and_groups() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("AA")?;
    let covered = count_states(alphabet, &sequence, &[(0, 1)], &[]);
    let sites = CandidateSites::from_sorted(1, (0..2).map(|pos| Candidate::explicit(pos, sequence[pos], 0)));
    let Err(error) = Layout::new(alphabet, &covered, &sites, std::iter::empty()) else {
      panic!("Two candidates cannot consume a single covered A");
    };
    assert!(error.to_string().contains("Explicit sites"));
    let messages = [&SparseSeqDistribution::default()];
    let missing = [&[(0, 2)][..]];
    let sites = CandidateSites::from_sorted(1, std::iter::empty());
    let groups = counted_groups(group_specs(&messages, &missing, &[]), &sites, &sequence, alphabet);
    let layout = Layout::new(alphabet, &covered, &sites, groups)?;
    let error = layout
      .visit_groups(|_, _| panic!("Invalid group reached evaluation"))
      .unwrap_err();
    assert!(error.to_string().contains("Partial groups"));
    Ok(())
  }

  #[test]
  fn test_counts_survive_branch_length_changes() -> Result<(), Report> {
    let tree = "((A:0.1,B:0.2)X:0.3,C:0.1)R;";
    let data = ">A\nACNNGT\n>B\nAG-NAT\n>C\nTCAGNN\n";
    let parsed = nwk_read(tree.as_bytes())?;
    let (_, sparse) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
    let mut lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let (sparse, _) = sparse.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    let original = Arc::clone(sparse.counts.as_ref().unwrap());
    for length in lengths.values_mut() {
      *length *= 3.0;
    }
    let mut fresh = sparse.clone();
    fresh.counts = None;
    let (updated, actual) = sparse.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    let (fresh, expected) = fresh.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    assert!(Arc::ptr_eq(&original, updated.counts.as_ref().unwrap()));
    assert_eq!(expected, actual);
    assert_eq!(
      helpers::edge_pairs(&parsed.graph, &fresh, 0)?,
      helpers::edge_pairs(&parsed.graph, &updated, 0)?
    );
    Ok(())
  }

  #[test]
  fn changed_history_matches_a_fresh_update() -> Result<(), Report> {
    let tree = "(A:0.1,B:0.2,C:0.3)R;";
    let parsed = nwk_read(tree.as_bytes())?;
    let graph = &parsed.graph;
    let schedule = GraphSchedule::new(graph)?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let gtr = make_nonuniform_gtr()?;
    let build = |a: &str, other: &str| {
      run_sparse_marginal_with_newick(tree, &format!(">A\n{a}\n>B\n{other}\n>C\n{other}\n"), &gtr)
    };
    let (_, original) = build("ACNTA", "ACGTA")?;
    let cache = original.counts.unwrap();
    for (a, other) in [
      ("GCNTA", "GCGTA"), // root only
      ("TCNTA", "ACGTA"), // substitution only
      ("ANNTA", "ACGTA"), // unknown endpoint
      ("AC-TA", "ACGTA"), // same missing interval, now a deletion
    ] {
      let (expected, fresh) = build(a, other)?;
      let mut edited = fresh.clone();
      edited.counts = Some(Arc::clone(&cache));
      let (actual, lh) = edited.marginal_update(graph, &lengths, &NoopCancel)?;
      assert!(!Arc::ptr_eq(&cache, actual.counts.as_ref().unwrap()), "{a}");
      assert_eq!(expected, lh.value());
      actual.check_fitch_counts(graph)?;
      assert_eq!(
        helpers::edge_pairs(graph, &fresh, 0)?,
        helpers::edge_pairs(graph, &actual, 0)?
      );
      let sequences = crate::test_utils::profile_node_sequences(&fresh.partition, &schedule, &fresh.node_states)?;
      for (key, seq) in &sequences {
        assert_eq!(
          History::Marginal(&fresh).sequence(&schedule, key, true)?,
          History::Marginal(&actual).sequence(&schedule, key, true)?
        );
        let left = fresh.posterior(&schedule, key);
        let right = actual.posterior(&schedule, key);
        for (pos, &state) in seq.iter().enumerate() {
          assert_eq!(
            left.profile_at(pos, state),
            right.profile_at(pos, state),
            "{a} at {key}:{pos}"
          );
        }
      }
    }
    Ok(())
  }

  #[test]
  fn test_length_mismatch_is_rejected_before_count_reuse() -> Result<(), Report> {
    let tree = "(A:0.1,B:0.1)R;";
    let parsed = nwk_read(tree.as_bytes())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let (_, sparse) = run_sparse_marginal_with_newick(tree, ">A\nAC\n>B\nAC\n", &make_nonuniform_gtr()?)?;
    let (mut sparse, _) = sparse.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    assert!(sparse.counts.is_some());
    sparse.partition.length += 1;
    let error = sparse
      .marginal_update(&parsed.graph, &lengths, &NoopCancel)
      .unwrap_err();
    assert!(error.to_string().contains("Fitch root length"));
    Ok(())
  }

  #[test]
  fn test_changed_insertion_letters_invalidate_counts() -> Result<(), Report> {
    let tree = "((A:0.3,(B:0.25,C:0.1)BC:0.2)ABC:0.25,D:0.4)root;";
    let parsed = nwk_read(tree.as_bytes())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let gtr = make_nonuniform_gtr()?;
    let build = |letter| run_sparse_marginal_with_newick(tree, &format!(">A\n-\n>B\n-\n>C\n{letter}\n>D\nG\n"), &gtr);
    let (_, original) = build('A')?;
    let (original, _) = original.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    let cache = original.counts.unwrap();
    let (expected, mut changed) = build('C')?;
    assert_eq!(original.partition.root_sequence, changed.partition.root_sequence);
    changed.counts = Some(Arc::clone(&cache));
    let (updated, actual) = changed.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    assert!(!Arc::ptr_eq(&cache, updated.counts.as_ref().unwrap()));
    pretty_assert_abs_diff_eq!(expected, actual.value(), epsilon = 1e-12);
    Ok(())
  }

  #[test]
  fn test_reference_change_preserves_likelihood_and_resolved_history() -> Result<(), Report> {
    let tree = "(A:0.12,B:0.1,C:0.09)root;";
    let data = ">A\nAANNAA\n>B\nAAAANA\n>C\nAAANAA\n";
    let parsed = nwk_read(tree.as_bytes())?;
    let graph = &parsed.graph;
    let (expected, mut sparse) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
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
    let original_counts = sparse.counts.clone();
    sparse.partition.root_sequence[0] = c;
    for edge in sparse.partition.obs_edges.values_mut() {
      edge.set_fitch_subs(vec![Sub::new(c, 0_usize, a)?]);
    }
    let (updated, actual) = sparse.marginal_update(graph, &lengths, &NoopCancel)?;
    if let Some(original_counts) = original_counts {
      assert!(!Arc::ptr_eq(&original_counts, updated.counts.as_ref().unwrap()));
    }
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
    use crate::test_utils::profile_node_sequences;
    use crate::test_utils::{BuiltPartitions, built_partitions, make_nonuniform_gtr};
    use eyre::Report;
    use itertools::Itertools;
    use itertools::izip;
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
        let stored = fitch
          .nodes
          .iter()
          .map(|(key, node)| (key, node.seq.composition.clone()))
          .collect::<treetime_graph::key_map::NodeMap<_>>();
        let (partition, node_states) = fitch.into_marginal_sparse(&tree.graph)?;
        let (sparse, _) = SparseReconstruction::seeded(partition, make_nonuniform_gtr()?, node_states)
          .marginal_update(&tree.graph, &lengths, &NoopCancel)?;
        assert_eq!(stored, sparse.check_fitch_counts(&tree.graph)?, "builder {source}");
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
      let states = profile_node_sequences(&sparse.partition, &schedule, &sparse.node_states)?;
      let mut expanded = EdgePairs::new();
      let mut visited = EdgePairs::new();
      for edge in graph.get_edges() {
        let key = edge.key();
        let backward = &sparse.edges.backward[&key];
        let forward = &sparse.edges.forward[&key];
        let parent = &states[&edge.source()];
        let child = &states[&edge.target()];
        let sites = expanded.entry((source, key)).or_default();
        for (pos, (&parent_state, &child_state)) in izip!(parent.iter(), child.iter()).enumerate() {
          if !range_contains(&sparse.partition.obs_nodes[&edge.source()].ranges.non_char, pos)
            && !range_contains(&sparse.partition.obs_nodes[&edge.target()].ranges.non_char, pos)
          {
            let outside = forward.msg_to_child.profile_at(pos, parent_state).map(bits);
            let subtree = backward.msg_to_parent.profile_at(pos, child_state).map(bits);
            *sites.entry((outside, subtree)).or_default() += 1;
          }
        }
        let pairs = visited.entry((source, key)).or_default();
        visit_edge_profiles(backward, forward, |pair| {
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
