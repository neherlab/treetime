#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::make_report;
  use crate::optimize::likelihood::evaluate_partitions;
  use crate::partition::history::History;
  use crate::partition::marginal::sparse::backward::leaf_message;
  use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
  use crate::partition::marginal::sparse::message::{
    Operand, Operation, ProfileSpace, combine_messages, group_specs, without_merging_missing,
  };
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::storage::sparse::{SharedTable, SharedTables, SparseNodeObs, SparseSeqDistribution};
  use crate::seq::composition::Composition;
  use crate::seq::mutation::Sub;
  use crate::test_utils::{
    NUC_ALPHABET, gen_alignment_with_indels, make_nonuniform_gtr, nuc_records, run_dense_marginal_with_newick,
    run_sparse_marginal_with_fold, run_sparse_marginal_with_newick,
  };
  use eyre::Report;
  use itertools::{Itertools, izip};
  use ndarray::{ArrayView1, aview1};
  use proptest::prelude::{ProptestConfig, prop_assert_eq, proptest};
  use proptest::test_runner::RngSeed;
  use std::fmt::Write;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{AsciiChar, LogLh, Seq};
  use treetime_utils::interval::range::range_contains;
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
      assert_eq!(1, message.shared.default[raw[0]].count);
      assert_eq!(1, message.shared.default[raw[3]].count);
    }
    Ok(())
  }

  #[test]
  fn test_missing_rows_cover_the_ranges_with_explicit_sites_tables_and_the_default() {
    use crate::partition::storage::sparse::{MissingRows, SharedProfiles};

    let state = NUC_ALPHABET.unknown();
    let mut message = SparseSeqDistribution::default();
    for pos in [1, 3, 7, 12] {
      message.variable.insert(pos, state, &[0.9, 0.1]);
    }
    let mut table = SharedTable {
      ranges: [(6, 9)].into(),
      ..SharedTable::default()
    };
    table.profiles.insert(state, 5, [0.2, 0.8].into_iter().collect());
    let mut default = SharedProfiles::default();
    default.insert(state, 7, [0.6, 0.4].into_iter().collect());
    message.shared = SharedTables::new(default, [table]);

    let rows = MissingRows::restrict(&message, &[(1, 5), (6, 10)]);
    assert_eq!(&[1, 3, 7], rows.variable.keys().copied().collect_vec().as_slice());
    let tables = rows.ranged.tables();
    assert_eq!(2, tables.len());
    assert_eq!(&[(6, 7), (8, 9)], &*tables[0].ranges);
    assert_eq!(&[0.2, 0.8], tables[0].profiles[state].dis.as_slice());
    assert_eq!(&[(2, 3), (4, 5), (9, 10)], &*tables[1].ranges);
    assert_eq!(&[0.6, 0.4], tables[1].profiles[state].dis.as_slice());
    assert!(tables.iter().all(|table| table.profiles[state].count == 0));
  }

  #[test]
  fn test_group_profiles_share_ranges_but_keep_independent_probabilities() {
    let state = NUC_ALPHABET.unknown();
    let mut group = SharedTable {
      ranges: [(1, 3), (5, 8)].into(),
      ..SharedTable::default()
    };
    group.profiles.insert(state, 5, [0.25, 0.75].into_iter().collect());
    let groups = SharedTables::new(crate::partition::storage::sparse::SharedProfiles::default(), [group]);
    let mapped = groups.map_dis(|p| p.iter().rev().copied().collect());
    assert!(std::sync::Arc::ptr_eq(
      &groups.ranged.tables()[0].ranges,
      &mapped.ranged.tables()[0].ranges
    ));
    assert_eq!(None, mapped.ranged.index_at(4));
    assert_eq!(Some(0), mapped.ranged.index_at(6));
    assert_eq!(&[0.25, 0.75], groups.ranged.tables()[0].profiles[state].dis.as_slice());
    assert_eq!(&[0.75, 0.25], mapped.ranged.tables()[0].profiles[state].dis.as_slice());
  }

  #[test]
  fn test_folding_uses_the_retained_group_profile() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("AAA")?;
    let mut message = SparseSeqDistribution::default();
    let mut group = SharedTable {
      ranges: [(0, 3)].into(),
      ..SharedTable::default()
    };
    let default = [0.7, 0.1, 0.1, 0.1];
    let partial = [0.4, 0.2, 0.2, 0.2];
    for state in alphabet.canonical() {
      message.shared.default.insert(state, 0, default.into_iter().collect());
      group
        .profiles
        .insert(state, usize::from(state == sequence[0]), partial.into_iter().collect());
    }
    message.shared = SharedTables::new(message.shared.default.clone(), [group]);
    let mut events = CandidateSiteEvents::with_capacity(1, 2);
    for (pos, profile) in [default, partial].iter().enumerate() {
      events.insert(pos, SiteSlot::State, sequence[pos]);
      message.variable.insert(pos, sequence[pos], profile);
    }
    let messages = [&message];
    let result = combine_messages(
      &Composition::with_seq(sequence.as_slice(), alphabet),
      &[Operand::multiply(messages[0])],
      &events.finish(),
      alphabet,
      None,
      &sequence,
      group_specs(&[&messages[0].shared.ranged], &[&[]], None, &[]),
      FoldTolerance::default(),
      ProfileSpace::Probability,
    )?;
    assert!(result.variable.contains_key(0));
    assert!(!result.variable.contains_key(1));
    assert_eq!(2, result.shared_at(1, sequence[1]).unwrap().count);
    assert_eq!(0, result.shared.default[sequence[0]].count);
    Ok(())
  }

  #[test]
  fn test_division_recovers_a_state_that_underflows_in_the_full_product() -> Result<(), Report> {
    use crate::partition::marginal::sparse::placement::{divisor_spread, saturated_winner};

    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("A")?;
    let mut full = SparseSeqDistribution::default();
    let mut divisor = SparseSeqDistribution::default();
    let log_row = [0.0_f64, -751.0, -900.0, -900.0];
    let arm = [1.0, (-48.0_f64).exp(), 1.0, 1.0];
    for state in alphabet.canonical() {
      let count = usize::from(state == sequence[0]);
      full.shared.default.insert(state, count, log_row.into_iter().collect());
      divisor.shared.default.insert(state, count, arm.into_iter().collect());
    }
    assert_eq!(log_row[1].exp(), 0.0);
    assert_eq!(saturated_winner(&log_row, 0.0), Some(0));
    assert_eq!(saturated_winner(&log_row, divisor_spread(&divisor)), None);
    let divided = combine_messages(
      &Composition::with_seq(sequence.as_slice(), alphabet),
      &[
        Operand {
          space: ProfileSpace::LogProbability,
          ..Operand::multiply(&full)
        },
        Operand {
          operation: Operation::Divide,
          ..Operand::multiply(&divisor)
        },
      ],
      &CandidateSiteEvents::with_capacity(2, 0).finish(),
      alphabet,
      None,
      &sequence,
      std::iter::empty(),
      FoldTolerance::EXACT,
      ProfileSpace::Probability,
    )?;
    let recovered = divided.shared.default[sequence[0]].dis[1];
    assert!(recovered > 0.0);
    assert!((recovered.ln() + 703.0).abs() < 1e-10);
    Ok(())
  }

  /// A message of zero likelihood cannot be divided out of a product: the result would be minus infinity minus minus
  /// infinity.
  #[test]
  fn test_dividing_out_an_impossible_message_is_an_error() -> Result<(), Report> {
    let alphabet = &*NUC_ALPHABET;
    let sequence = Seq::try_from_str("AAA")?;
    let mut message = SparseSeqDistribution::default();
    for state in alphabet.canonical() {
      let count = usize::from(state == sequence[0]) * sequence.len();
      message
        .shared
        .default
        .insert(state, count, [0.7, 0.1, 0.1, 0.1].into_iter().collect());
    }
    let mut impossible = message.clone();
    impossible.log_lh = LogLh::new(f64::NEG_INFINITY);
    let result = combine_messages(
      &Composition::with_seq(sequence.as_slice(), alphabet),
      &[
        Operand::multiply(&message),
        Operand {
          operation: Operation::Divide,
          ..Operand::multiply(&impossible)
        },
      ],
      &CandidateSiteEvents::with_capacity(2, 0).finish(),
      alphabet,
      None,
      &sequence,
      std::iter::empty(),
      FoldTolerance::default(),
      ProfileSpace::Probability,
    );
    let error = result
      .err()
      .ok_or_else(|| make_report!("Dividing out an impossible message gave a result"))?;
    assert!(
      format!("{error:?}").contains("zero likelihood"),
      "unexpected error: {error:?}"
    );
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
    let a = sparse.partition.root_sequence()[0];
    let c = Seq::try_from_str("C")?[0];
    sparse.partition.root_sequence_mut()[0] = c;
    sparse
      .partition
      .obs_nodes_mut()
      .get_mut(root)
      .unwrap()
      .composition
      .add_sub(&Sub::new(a, 0_usize, c)?);
    for edge in sparse.partition.obs_edges_mut().values_mut() {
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

  fn state_totals(message: &SparseSeqDistribution) -> Vec<(AsciiChar, usize)> {
    let mut totals = std::collections::BTreeMap::new();
    for profiles in message.shared.tables() {
      for profile in profiles.iter() {
        *totals.entry(profile.state).or_insert(0) += profile.count;
      }
    }
    for (_, profile) in &message.variable {
      *totals.entry(profile.state).or_insert(0) += 1;
    }
    totals.into_iter().collect()
  }

  #[test]
  fn test_merging_missing_tables_changes_no_row_count_or_likelihood() -> Result<(), Report> {
    let n_sites: usize = 120;
    let base: Vec<u8> = (0..n_sites).map(|i| b"ACGT"[(i * 7 + i.div_euclid(5)) % 4]).collect();
    let mut fasta = String::new();
    let mut leaves = vec![];
    for index in 0..62 {
      let mut seq = base.clone();
      let start = (index * 13) % 90;
      let end = start + 6 + index % 5;
      seq[start..end].fill(b'N');
      if index % 2 == 0 {
        seq[end + 4..end + 7].fill(b'N');
      }
      if (30..60).contains(&index) && !(start..end).contains(&2) {
        seq[2] = b'T';
      }
      let name = if index < 60 {
        format!("L{index}")
      } else {
        seq[100..110].fill(b'N');
        format!("X{index}")
      };
      writeln!(fasta, ">{name}\n{}", String::from_utf8(seq)?)?;
      if index < 60 {
        leaves.push(format!("{name}:0.00001"));
      }
    }
    let tree = format!("({},(X60:0.00001,X61:0.00001)X:0.00001)root;", leaves.join(","));
    let model = make_nonuniform_gtr()?;
    let parsed = nwk_read(tree.as_bytes())?;
    let records = nuc_records(&fasta)?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let run = |merge: bool| {
      pool.install(|| {
        let go = || {
          run_sparse_marginal_with_fold(
            &parsed.graph,
            &parsed.branch_lengths,
            &parsed.names,
            &records,
            model.clone(),
            FoldTolerance::default(),
          )
        };
        if merge { go() } else { without_merging_missing(go) }
      })
    };
    let (merged_lh, merged) = run(true)?;
    let (plain_lh, plain) = run(false)?;
    pretty_assert_abs_diff_eq!(merged_lh, plain_lh, epsilon = 1e-10);

    let alphabet = &*NUC_ALPHABET;
    let mut tables = (0, 0);
    for edge in parsed.graph.get_edges() {
      let key = edge.key();
      let a = &merged.edges.forward[&key].msg_to_child;
      let b = &plain.edges.forward[&key].msg_to_child;
      tables.0 += a.shared.ranged.tables().len();
      tables.1 += b.shared.ranged.tables().len();
      assert_eq!(state_totals(a), state_totals(b), "edge {key}");
      let no_data = &merged.edges.backward[&key].child_no_data;
      for table in a.shared.ranged.tables() {
        let inside = table
          .ranges
          .iter()
          .flat_map(|&(start, end)| start..end)
          .map(|pos| range_contains(no_data, pos))
          .collect_vec();
        assert!(inside.iter().all(|&x| x) || !inside.iter().any(|&x| x), "edge {key}");
      }
      for pos in 0..n_sites {
        for state in alphabet.canonical() {
          match (a.profile_at(pos, state), b.profile_at(pos, state)) {
            (Some(x), Some(y)) => pretty_assert_abs_diff_eq!(aview1(x), aview1(y), epsilon = 1e-12),
            (x, y) => assert_eq!(x.is_none(), y.is_none(), "edge {key} position {pos}"),
          }
        }
      }
      let contribution = |recon: &crate::partition::marginal::reconstruction::SparseReconstruction| {
        recon
          .partition
          .create_edge_contribution(&recon.gtr, &recon.edges.backward, &recon.edges.forward, key)
      };
      let (ca, cb) = (contribution(&merged)?, contribution(&plain)?);
      for length in [1e-6, 1e-3, 0.1] {
        let x = evaluate_partitions(std::slice::from_ref(&ca), length)?;
        let y = evaluate_partitions(std::slice::from_ref(&cb), length)?;
        pretty_assert_abs_diff_eq!(x.log_lh.value(), y.log_lh.value(), epsilon = 1e-9);
        pretty_assert_abs_diff_eq!(x.derivative, y.derivative, epsilon = 1e-6);
      }
    }
    for key in parsed.graph.get_nodes().map(|node| node.key()) {
      let (a, b) = (&merged.node_states[&key].profile, &plain.node_states[&key].profile);
      for pos in 0..n_sites {
        for state in alphabet.canonical() {
          if let (Some(x), Some(y)) = (a.profile_at(pos, state), b.profile_at(pos, state)) {
            pretty_assert_abs_diff_eq!(aview1(x), aview1(y), epsilon = 1e-12);
          }
        }
      }
    }
    assert!(tables.0 < tables.1, "merged {} of {} tables", tables.0, tables.1);

    let l0 = parsed
      .graph
      .get_edges()
      .find(|edge| parsed.names[edge.target()] == *"L0")
      .ok_or_else(|| make_report!("no edge to L0"))?
      .key();
    let message = &merged.edges.forward[&l0].msg_to_child;
    assert!(message.variable.get(2).is_some());
    assert!(plain.edges.forward[&l0].msg_to_child.variable.get(2).is_some());
    let table = message
      .shared
      .ranged
      .index_at(2)
      .ok_or_else(|| make_report!("no table at position 2 towards L0"))?;
    let table = &message.shared.ranged.tables()[table];
    for (profile, default) in izip!(table.profiles.iter(), message.shared.default.iter()) {
      assert_eq!(profile.state, default.state);
      assert!(izip!(&profile.dis, &default.dis).all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    let positions = table.ranges.iter().map(|&(start, end)| end - start).sum::<usize>();
    let explicit = table
      .ranges
      .iter()
      .flat_map(|&(start, end)| start..end)
      .filter(|&pos| message.variable.get(pos).is_some())
      .count();
    assert!(explicit >= 1);
    assert_eq!(
      table.profiles.iter().map(|profile| profile.count).sum::<usize>() + explicit,
      positions
    );
    Ok(())
  }

  #[test]
  fn test_missing_sibling_outside_odds() -> Result<(), Report> {
    let tree = "(A:0.00001,B:0.00001,C:0.00001,D:0.1)root;";
    let rest = "A".repeat(255);
    let data = format!(">A\nA{rest}\n>B\nA{rest}\n>C\nA{rest}\n>D\nN{rest}\n");
    let model = make_nonuniform_gtr()?;
    let (_, dense) = run_dense_marginal_with_newick(tree, &data, &model)?;
    let parsed = nwk_read(tree.as_bytes())?;
    let records = nuc_records(&data)?;
    let edge = parsed
      .graph
      .get_edges()
      .find(|edge| parsed.names[edge.target()] == *"A")
      .unwrap()
      .key();
    let state = Seq::try_from_str("A")?[0];
    let without_prior = &dense.edges.forward[&edge].msg_to_child.dis.row(0) / model.pi();
    let expected = &without_prior / without_prior.sum();
    let log_odds = |profile: ArrayView1<'_, f64>| profile.mapv(|p| (p / profile[0]).ln());
    for fold in [FoldTolerance::EXACT, FoldTolerance::default()] {
      let (_, sparse) = run_sparse_marginal_with_fold(
        &parsed.graph,
        &parsed.branch_lengths,
        &parsed.names,
        &records,
        model.clone(),
        fold,
      )?;
      let actual = aview1(sparse.edges.forward[&edge].msg_to_child.profile_at(0, state).unwrap());
      if fold.absolute == 0.0 {
        pretty_assert_abs_diff_eq!(log_odds(expected.view()), log_odds(actual), epsilon = 1e-10);
      } else {
        pretty_assert_abs_diff_eq!(expected.view(), actual, epsilon = fold.absolute);
      }
    }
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
    use crate::test_utils::{BuiltPartitions, built_partitions, make_nonuniform_gtr};
    use eyre::Report;
    use itertools::Itertools;
    use std::collections::BTreeMap;
    use treetime_graph::edge::GraphEdgeKey;
    use treetime_graph::graph::Graph;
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
      let sequences = sparse.likelihood_keys(graph)?;
      let with_prior =
        |dis: &[f64]| -> Vec<f64> { dis.iter().zip(sparse.gtr.pi()).map(|(&value, &p)| value * p).collect() };
      let mut expanded = EdgePairs::new();
      let mut visited = EdgePairs::new();
      for edge in graph.get_edges() {
        let key = edge.key();
        let backward = &sparse.edges.backward[&key];
        let forward = &sparse.edges.forward[&key];
        let parent = &sequences[&edge.source()];
        let child = &sequences[&edge.target()];
        let sites = expanded.entry((source, key)).or_default();
        for (pos, (&parent_state, &child_state)) in parent.iter().zip_eq(child.iter()).enumerate() {
          if !range_contains(&backward.child_no_data, pos) {
            let outside = forward
              .msg_to_child
              .profile_at(pos, parent_state)
              .map(|dis| bits(&with_prior(dis)));
            let subtree = backward.msg_to_parent.profile_at(pos, child_state).map(bits);
            *sites.entry((outside, subtree)).or_default() += 1;
          }
        }
        let pairs = visited.entry((source, key)).or_default();
        visit_edge_profiles(
          backward,
          forward,
          &sparse.partition.obs_edges()[&key],
          sparse.gtr.pi(),
          |pair| {
            *pairs
              .entry((Some(bits(&pair.outside)), Some(bits(pair.subtree))))
              .or_default() += pair.count;
          },
        )?;
      }
      Ok((expanded, visited))
    }

    fn bits(profile: &[f64]) -> Vec<u64> {
      profile.iter().map(|p| p.to_bits()).collect()
    }
  }
}
