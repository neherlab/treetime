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
    Operand, Operation, ProfileSpace, combine_messages, group_specs,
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
  use itertools::Itertools;
  use ndarray::{ArrayView1, aview1};
  use proptest::prelude::{ProptestConfig, prop_assert_eq, proptest};
  use proptest::test_runner::RngSeed;
  use std::fmt::Write;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{LogLh, Seq};
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[test]
  fn test_leaf_fixed_profiles_list_resolved_and_unresolved_ambiguities() -> Result<(), Report> {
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
      assert!(message.shared.default.get(raw[0]).is_some());
      assert!(message.shared.default.get(raw[3]).is_some());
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
    table.profiles.insert(state, [0.2, 0.8].into_iter().collect());
    let mut default = SharedProfiles::default();
    default.insert(state, [0.6, 0.4].into_iter().collect());
    message.shared = SharedTables::new(default, [table]);

    let rows = MissingRows::restrict(&message, &[(1, 5), (6, 10)]);
    assert_eq!(&[1, 3, 7], rows.variable.keys().copied().collect_vec().as_slice());
    let profiles = rows.ranged.profiles();
    assert_eq!(2, profiles.len());
    let (table_idx, default_idx) = if rows.ranged.index_at(6) == Some(0) {
      (0, 1)
    } else {
      (1, 0)
    };
    assert_eq!(vec![(6, 7), (8, 9)], rows.ranged.ranges_of(table_idx));
    assert_eq!(&[0.2, 0.8], profiles[table_idx][state].dis.as_slice());
    assert_eq!(vec![(2, 3), (4, 5), (9, 10)], rows.ranged.ranges_of(default_idx));
    assert_eq!(&[0.6, 0.4], profiles[default_idx][state].dis.as_slice());
  }

  #[test]
  fn test_group_profiles_share_ranges_but_keep_independent_probabilities() {
    let state = NUC_ALPHABET.unknown();
    let mut group = SharedTable {
      ranges: [(1, 3), (5, 8)].into(),
      ..SharedTable::default()
    };
    group.profiles.insert(state, [0.25, 0.75].into_iter().collect());
    let groups = SharedTables::new(crate::partition::storage::sparse::SharedProfiles::default(), [group]);
    let mapped = groups.map_dis(|p| p.iter().rev().copied().collect());
    assert!(std::sync::Arc::ptr_eq(
      groups.ranged.spans_arc().expect("has spans"),
      mapped.ranged.spans_arc().expect("has spans"),
    ));
    assert_eq!(None, mapped.ranged.index_at(4));
    assert_eq!(Some(0), mapped.ranged.index_at(6));
    assert_eq!(&[0.25, 0.75], groups.ranged.profile(0)[state].dis.as_slice());
    assert_eq!(&[0.75, 0.25], mapped.ranged.profile(0)[state].dis.as_slice());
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
      message.shared.default.insert(state, default.into_iter().collect());
      group.profiles.insert(state, partial.into_iter().collect());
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
      group_specs(&[&messages[0].shared.ranged], &[&[]], &[]),
      FoldTolerance::default(),
      ProfileSpace::Probability,
    )?;
    assert!(result.variable.contains_key(0));
    assert!(!result.variable.contains_key(1));
    assert_eq!(Some(0), result.shared.ranged.index_at(1));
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
      full.shared.default.insert(state, log_row.into_iter().collect());
      divisor.shared.default.insert(state, arm.into_iter().collect());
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
      message
        .shared
        .default
        .insert(state, [0.7, 0.1, 0.1, 0.1].into_iter().collect());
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

  #[test]
  fn test_unaligned_downward_messages_fold_default_missing_ranges_and_match_exact() -> Result<(), Report> {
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
    let (default_lh, folded) = run_sparse_marginal_with_fold(
      &parsed.graph,
      &parsed.branch_lengths,
      &parsed.names,
      &records,
      model.clone(),
      FoldTolerance::default(),
    )?;
    let (exact_lh, exact) = run_sparse_marginal_with_fold(
      &parsed.graph,
      &parsed.branch_lengths,
      &parsed.names,
      &records,
      model,
      FoldTolerance::EXACT,
    )?;
    pretty_assert_abs_diff_eq!(default_lh, exact_lh, epsilon = 1e-6);

    let alphabet = &*NUC_ALPHABET;
    for edge in parsed.graph.get_edges() {
      let key = edge.key();
      let contribution = |recon: &crate::partition::marginal::reconstruction::SparseReconstruction| {
        recon
          .partition
          .create_edge_contribution(&recon.gtr, &recon.edges.backward, &recon.edges.forward, key)
      };
      let (ca, cb) = (contribution(&folded)?, contribution(&exact)?);
      for length in [1e-6, 1e-3, 0.1] {
        let x = evaluate_partitions(std::slice::from_ref(&ca), length)?;
        let y = evaluate_partitions(std::slice::from_ref(&cb), length)?;
        pretty_assert_abs_diff_eq!(x.log_lh.value(), y.log_lh.value(), epsilon = 1e-5);
        pretty_assert_abs_diff_eq!(x.derivative, y.derivative, epsilon = 1e-3);
      }
    }
    for key in parsed.graph.get_nodes().map(|node| node.key()) {
      let (a, b) = (&folded.node_states[&key].profile, &exact.node_states[&key].profile);
      for pos in 0..n_sites {
        for state in alphabet.canonical() {
          if let (Some(x), Some(y)) = (a.profile_at(pos, state), b.profile_at(pos, state)) {
            pretty_assert_abs_diff_eq!(aview1(x), aview1(y), epsilon = 1e-6);
          }
        }
      }
    }
    // With OutputLayout removed, L0's newly missing ranges matching the default fold directly into the default table.
    let l0 = parsed
      .graph
      .get_edges()
      .find(|edge| parsed.names[edge.target()] == *"L0")
      .ok_or_else(|| make_report!("no edge to L0"))?
      .key();
    let message = &folded.edges.forward[&l0].msg_to_child;
    assert!(message.variable.get(2).is_some());
    assert_eq!(message.shared.ranged.index_at(2), None);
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

  #[test]
  fn test_combine_messages_merges_unequal_normalizers_and_coalesces_adjacent_spans() -> Result<(), Report> {
    use crate::partition::storage::sparse::SharedProfiles;

    let alphabet = &*NUC_ALPHABET;
    // 20 sites of 'A': [0, 12) has factor normalizer 0.2, [12, 20) has factor normalizer 0.5,
    // both yielding the exact same normalized profile [0.5, 0.25, 0.125, 0.125].
    let sequence = Seq::try_from_str(&"A".repeat(20))?;
    let mut msg_a = SparseSeqDistribution::default();
    let mut msg_b = SparseSeqDistribution::default();
    let default_a = [0.8, 0.1, 0.05, 0.05];
    let default_b = [0.7, 0.1, 0.1, 0.1];
    let row_left_a = [0.4, 0.2, 0.1, 0.1]; // times row_left_b = [0.5, 0.5, 0.5, 0.5] -> sum 0.4 -> norm [0.5, 0.25, 0.125, 0.125]
    let row_left_b = [0.5, 0.5, 0.5, 0.5];
    let row_right_a = [0.5, 0.25, 0.125, 0.125]; // times row_right_b = [0.8, 0.8, 0.8, 0.8] -> sum 0.8 -> norm [0.5, 0.25, 0.125, 0.125]
    let row_right_b = [0.8, 0.8, 0.8, 0.8];

    let mut t_left_a = SharedProfiles::default();
    let mut t_left_b = SharedProfiles::default();
    let mut t_right_a = SharedProfiles::default();
    let mut t_right_b = SharedProfiles::default();
    for state in alphabet.canonical() {
      msg_a.shared.default.insert(state, default_a.into_iter().collect());
      msg_b.shared.default.insert(state, default_b.into_iter().collect());
      t_left_a.insert(state, row_left_a.into_iter().collect());
      t_left_b.insert(state, row_left_b.into_iter().collect());
      t_right_a.insert(state, row_right_a.into_iter().collect());
      t_right_b.insert(state, row_right_b.into_iter().collect());
    }
    msg_a.shared = SharedTables::new(
      msg_a.shared.default.clone(),
      [
        SharedTable {
          ranges: [(0, 12)].into(),
          profiles: t_left_a,
        },
        SharedTable {
          ranges: [(12, 20)].into(),
          profiles: t_right_a,
        },
      ],
    );
    msg_b.shared = SharedTables::new(
      msg_b.shared.default.clone(),
      [
        SharedTable {
          ranges: [(0, 12)].into(),
          profiles: t_left_b,
        },
        SharedTable {
          ranges: [(12, 20)].into(),
          profiles: t_right_b,
        },
      ],
    );

    let result = combine_messages(
      &Composition::with_seq(sequence.as_slice(), alphabet),
      &[Operand::multiply(&msg_a), Operand::multiply(&msg_b)],
      &CandidateSiteEvents::with_capacity(2, 0).finish(),
      alphabet,
      None,
      &sequence,
      group_specs(&[&msg_a.shared.ranged, &msg_b.shared.ranged], &[&[], &[]], &[]),
      FoldTolerance::default(),
      ProfileSpace::Probability,
    )?;

    // Adjacent spans [0, 12) and [12, 20) merged into 1 profile and 1 coalesced span [0, 20).
    assert_eq!(result.shared.ranged.len(), 1);
    assert_eq!(result.shared.ranged.spans(), &[(0, 20, 0)]);
    // Exact log-likelihood preserves 12 * ln(0.4) + 8 * ln(0.8), NOT 20 * ln(0.4).
    let expected_lh = 12.0 * 0.4_f64.ln() + 8.0 * 0.8_f64.ln();
    pretty_assert_abs_diff_eq!(result.log_lh.value(), expected_lh, epsilon = 1e-12);

    // Commuted identical factor pairs merge bit-identically even under FoldTolerance::EXACT.
    let mut comm_a = SparseSeqDistribution::default();
    let mut comm_b = SparseSeqDistribution::default();
    let mut p1 = SharedProfiles::default();
    let mut p2 = SharedProfiles::default();
    for state in alphabet.canonical() {
      comm_a.shared.default.insert(state, default_a.into_iter().collect());
      comm_b.shared.default.insert(state, default_b.into_iter().collect());
      p1.insert(state, row_left_a.into_iter().collect());
      p2.insert(state, row_left_b.into_iter().collect());
    }
    comm_a.shared = SharedTables::new(
      comm_a.shared.default.clone(),
      [
        SharedTable {
          ranges: [(0, 12)].into(),
          profiles: p1.clone(),
        },
        SharedTable {
          ranges: [(12, 20)].into(),
          profiles: p2.clone(),
        },
      ],
    );
    comm_b.shared = SharedTables::new(
      comm_b.shared.default.clone(),
      [
        SharedTable {
          ranges: [(0, 12)].into(),
          profiles: p2,
        },
        SharedTable {
          ranges: [(12, 20)].into(),
          profiles: p1,
        },
      ],
    );
    let exact = combine_messages(
      &Composition::with_seq(sequence.as_slice(), alphabet),
      &[Operand::multiply(&comm_a), Operand::multiply(&comm_b)],
      &CandidateSiteEvents::with_capacity(2, 0).finish(),
      alphabet,
      None,
      &sequence,
      group_specs(&[&comm_a.shared.ranged, &comm_b.shared.ranged], &[&[], &[]], &[]),
      FoldTolerance::EXACT,
      ProfileSpace::Probability,
    )?;
    assert_eq!(exact.shared.ranged.len(), 1);
    assert_eq!(exact.shared.ranged.spans(), &[(0, 20, 0)]);
    Ok(())
  }

  #[test]
  fn test_combine_messages_does_not_merge_tables_differing_on_zero_count_state() -> Result<(), Report> {
    use crate::partition::storage::sparse::SharedProfiles;

    let alphabet = &*NUC_ALPHABET;
    // Sequence has only 'A's, so 'C'/'G'/'T' have count 0.
    let sequence = Seq::try_from_str("AAAAAA")?;
    let mut msg = SparseSeqDistribution::default();
    let default_row = [0.9, 0.05, 0.025, 0.025];
    let shared_a = [0.4, 0.2, 0.2, 0.2];
    let c_left = [0.1, 0.7, 0.1, 0.1];
    let c_right = [0.1, 0.1, 0.7, 0.1];

    let mut t_left = SharedProfiles::default();
    let mut t_right = SharedProfiles::default();
    for state in alphabet.canonical() {
      msg.shared.default.insert(state, default_row.into_iter().collect());
      let left_row = if state == alphabet.canonical().nth(1).unwrap() {
        c_left
      } else {
        shared_a
      };
      let right_row = if state == alphabet.canonical().nth(1).unwrap() {
        c_right
      } else {
        shared_a
      };
      t_left.insert(state, left_row.into_iter().collect());
      t_right.insert(state, right_row.into_iter().collect());
    }
    msg.shared = SharedTables::new(
      msg.shared.default.clone(),
      [
        SharedTable {
          ranges: [(0, 3)].into(),
          profiles: t_left,
        },
        SharedTable {
          ranges: [(3, 6)].into(),
          profiles: t_right,
        },
      ],
    );

    let result = combine_messages(
      &Composition::with_seq(sequence.as_slice(), alphabet),
      &[Operand::multiply(&msg)],
      &CandidateSiteEvents::with_capacity(1, 0).finish(),
      alphabet,
      None,
      &sequence,
      group_specs(&[&msg.shared.ranged], &[&[]], &[]),
      FoldTolerance::default(),
      ProfileSpace::Probability,
    )?;

    // Even though 'C' has count 0, its row differs between [0, 3) and [3, 6), so the two tables must remain separate.
    assert_eq!(result.shared.ranged.len(), 2);
    assert_eq!(result.shared.ranged.spans().len(), 2);
    Ok(())
  }

  #[test]
  fn test_propagate_raw_collapses_identical_propagated_tables_and_coalesces_spans() -> Result<(), Report> {
    use crate::gtr::get_gtr::{JC69Params, jc69};
    use crate::partition::marginal::sparse::message::propagate_raw;
    use crate::partition::storage::sparse::SharedProfiles;

    let alphabet = &*NUC_ALPHABET;
    // Under symmetric JC69, a very long branch drives every normalized vector to the exact same stationary limit.
    let model = jc69(JC69Params::default())?;
    let exp_qt = model.expQt(1000.0).t().to_owned();

    let mut msg = SparseSeqDistribution {
      log_lh: LogLh::new(-12.5),
      ..SparseSeqDistribution::default()
    };
    let mut t0 = SharedProfiles::default();
    let mut t1 = SharedProfiles::default();
    for state in alphabet.canonical() {
      msg.shared.default.insert(state, [0.5, 0.25, 0.125, 0.125].into_iter().collect());
      t0.insert(state, [0.25, 0.25, 0.25, 0.25].into_iter().collect());
      t1.insert(state, [0.125, 0.5, 0.25, 0.125].into_iter().collect());
    }
    msg.shared = SharedTables::new(
      msg.shared.default.clone(),
      [
        SharedTable {
          ranges: [(0, 5)].into(),
          profiles: t0,
        },
        SharedTable {
          ranges: [(5, 10)].into(),
          profiles: t1,
        },
      ],
    );

    let propagated = propagate_raw(&exp_qt, &msg);
    assert_eq!(propagated.log_lh, msg.log_lh);
    assert!(propagated.shared.ranged.is_empty());

    // Under nonuniform GTR, two distinct tables that propagate to identical raw vectors coalesce their adjacent spans
    // without touching the default table (whose pi^T v differs).
    let gtr = make_nonuniform_gtr()?;
    let gtr_exp = gtr.expQt(1000.0).t().to_owned();
    let mut gtr_msg = SparseSeqDistribution {
      log_lh: LogLh::new(-7.0),
      ..SparseSeqDistribution::default()
    };
    let mut g0 = SharedProfiles::default();
    let mut g1 = SharedProfiles::default();
    for state in alphabet.canonical() {
      gtr_msg
        .shared
        .default
        .insert(state, [0.85, 0.05, 0.05, 0.05].into_iter().collect());
      g0.insert(state, [0.25, 0.25, 0.25, 0.25].into_iter().collect());
      g1.insert(state, [0.25, 0.25, 0.25, 0.25].into_iter().collect());
    }
    gtr_msg.shared = SharedTables::new(
      gtr_msg.shared.default.clone(),
      [
        SharedTable {
          ranges: [(0, 5)].into(),
          profiles: g0,
        },
        SharedTable {
          ranges: [(5, 10)].into(),
          profiles: g1,
        },
      ],
    );
    let gtr_prop = propagate_raw(&gtr_exp, &gtr_msg);
    assert_eq!(gtr_prop.log_lh, gtr_msg.log_lh);
    assert_eq!(gtr_prop.shared.ranged.len(), 1);
    assert_eq!(gtr_prop.shared.ranged.spans(), &[(0, 10, 0)]);
    Ok(())
  }

  #[test]
  fn test_inherited_merging_does_not_chain_approximate_replacements() {
    use crate::partition::storage::sparse::{ProfileDict, ProfileMatch, RangedTables, SharedProfiles};

    let alphabet = &*NUC_ALPHABET;
    let fold = FoldTolerance::default();
    let step = 0.9 * fold.absolute;
    let make = |shift: f64| {
      let mut profiles = SharedProfiles::default();
      for state in alphabet.canonical() {
        profiles.insert(state, [0.5 - shift, 0.2 + shift, 0.2, 0.1].into_iter().collect());
      }
      profiles
    };
    let table_a = make(0.0);
    let table_b = make(step);
    let table_c = make(2.0 * step);
    assert!(fold.is_close(&table_a[alphabet.canonical().next().unwrap()].dis, &table_b[alphabet.canonical().next().unwrap()].dis));
    assert!(fold.is_close(&table_b[alphabet.canonical().next().unwrap()].dis, &table_c[alphabet.canonical().next().unwrap()].dis));
    assert!(!fold.is_close(&table_a[alphabet.canonical().next().unwrap()].dis, &table_c[alphabet.canonical().next().unwrap()].dis));

    // Inherited intermediate uses ExactBits only, so B and C stay distinct until final assembly.
    let mut inherited_dict = ProfileDict::new(ProfileMatch::ExactBits);
    let (id_b, _) = inherited_dict.find_or_insert(table_b);
    let (id_c, _) = inherited_dict.find_or_insert(table_c);
    assert_ne!(id_b, id_c);
    let inherited = RangedTables::from_sorted_spans(inherited_dict.into_profiles(), vec![(0, 5, id_b), (5, 10, id_c)]);

    // Case 1: destination A is the product default. B folds into default; C stays separate (not chained into A).
    let merged_default = RangedTables::merge_disjoint_with(
      &RangedTables::default(),
      &inherited,
      &table_a,
      Some(ProfileMatch::for_probability(fold)),
    );
    assert_eq!(merged_default.index_at(2), None, "B within 0.9*eps of default A folds");
    assert_eq!(merged_default.index_at(7), Some(0), "C at 1.8*eps from default A must not chain");
    assert_eq!(merged_default.len(), 1);

    // Case 2: destination A is an exceptional table in msg.shared.ranged. B merges into A; C stays separate.
    let unrelated_default = make(0.2);
    let existing = RangedTables::from_sorted_spans(vec![table_a], vec![(10, 15, 0)]);
    let merged_ranged = RangedTables::merge_disjoint_with(
      &existing,
      &inherited,
      &unrelated_default,
      Some(ProfileMatch::for_probability(fold)),
    );
    assert_eq!(merged_ranged.index_at(2), Some(0), "B merges into existing table A");
    assert_eq!(merged_ranged.index_at(12), Some(0));
    assert_eq!(merged_ranged.index_at(7), Some(1), "C at 1.8*eps from A must not chain into A");
    assert_eq!(merged_ranged.len(), 2);
  }

  #[test]
  fn test_merge_policy_controls_isolate_product_and_propagation_merging() -> Result<(), Report> {
    use crate::gtr::get_gtr::{JC69Params, jc69};
    use crate::partition::marginal::sparse::message::{
      ProductMergePolicy, PropagateMergePolicy, propagate_raw, with_merge_policies,
    };
    use crate::partition::storage::sparse::SharedProfiles;

    let alphabet = &*NUC_ALPHABET;
    let fold = FoldTolerance::default();
    let eps = 0.5 * fold.absolute;
    let sequence = Seq::try_from_str("AAAAAAAAAAAA")?;
    let mut msg = SparseSeqDistribution::default();
    let default_row = [0.9, 0.05, 0.025, 0.025];
    let row0 = [0.5, 0.25, 0.125, 0.125];
    let row_approx = [0.5 - eps, 0.25 + eps, 0.125, 0.125];

    let mut t0 = SharedProfiles::default();
    let mut t1 = SharedProfiles::default();
    let mut t2 = SharedProfiles::default();
    for state in alphabet.canonical() {
      msg.shared.default.insert(state, default_row.into_iter().collect());
      t0.insert(state, row0.into_iter().collect());
      t1.insert(state, row0.into_iter().collect());
      t2.insert(state, row_approx.into_iter().collect());
    }
    msg.shared = SharedTables::new(
      msg.shared.default.clone(),
      [
        SharedTable { ranges: [(0, 4)].into(), profiles: t0 },
        SharedTable { ranges: [(4, 8)].into(), profiles: t1 },
        SharedTable { ranges: [(8, 12)].into(), profiles: t2 },
      ],
    );

    let run_product = |policy: ProductMergePolicy| {
      with_merge_policies(policy, PropagateMergePolicy::Off, || {
        combine_messages(
          &Composition::with_seq(sequence.as_slice(), alphabet),
          &[Operand::multiply(&msg)],
          &CandidateSiteEvents::with_capacity(1, 0).finish(),
          alphabet,
          None,
          &sequence,
          group_specs(&[&msg.shared.ranged], &[&[]], &[]),
          fold,
          ProfileSpace::Probability,
        )
      })
    };
    assert_eq!(run_product(ProductMergePolicy::Off)?.shared.ranged.len(), 3);
    assert_eq!(run_product(ProductMergePolicy::Exact)?.shared.ranged.len(), 2);
    assert_eq!(run_product(ProductMergePolicy::Approximate)?.shared.ranged.len(), 1);

    // Verify propagation merge switch isolates exact raw propagation merging.
    let exp_qt = jc69(JC69Params::default())?.expQt(1000.0).t().to_owned();
    let mut prop_msg = SparseSeqDistribution::default();
    let mut p0 = SharedProfiles::default();
    for state in alphabet.canonical() {
      prop_msg.shared.default.insert(state, [0.5, 0.25, 0.125, 0.125].into_iter().collect());
      p0.insert(state, [0.25, 0.25, 0.25, 0.25].into_iter().collect());
    }
    prop_msg.shared = SharedTables::new(
      prop_msg.shared.default.clone(),
      [SharedTable { ranges: [(0, 6)].into(), profiles: p0 }],
    );
    let prop_off = with_merge_policies(ProductMergePolicy::Off, PropagateMergePolicy::Off, || {
      propagate_raw(&exp_qt, &prop_msg)
    });
    let prop_on = with_merge_policies(ProductMergePolicy::Off, PropagateMergePolicy::ExactRaw, || {
      propagate_raw(&exp_qt, &prop_msg)
    });
    assert_eq!(prop_off.shared.ranged.len(), 1);
    assert_eq!(prop_on.shared.ranged.len(), 0);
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
        let composition = sparse.partition.cached_composition_index()?;
        visit_edge_profiles(
          &composition,
          &sparse.partition.alphabet,
          sparse.partition.length,
          edge.source(),
          edge.target(),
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

  #[test]
  fn test_combine_messages_log_lh_is_bit_identical_and_borrowed_log_tables_match() -> Result<(), Report> {
    use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
    use crate::partition::marginal::sparse::message::{
      Operand, Operation, ProfileSpace, combine_messages, combine_messages_log_lh, group_specs,
    };
    use crate::partition::storage::sparse::{SharedProfiles, SharedTable, SharedTables, SparseSeqDistribution};
    use crate::partition::storage::var_pos_map::VarPosMap;
    use crate::seq::composition::Composition;
    use ndarray::arr1;
    use smallvec::smallvec;

    let alphabet = &*NUC_ALPHABET;
    let seq = Seq::try_from_str("ACGTACGTAAACCCGGGTTTACGTACGTAC")?;
    let comp = Composition::with_seq(&seq, alphabet);
    let make_table = |rows: [[f64; 4]; 4]| {
      let mut profiles = SharedProfiles::default();
      for (idx, state) in alphabet.canonical().enumerate() {
        profiles.insert(state, smallvec![rows[idx][0], rows[idx][1], rows[idx][2], rows[idx][3]]);
      }
      profiles
    };
    let mut msg_a = SparseSeqDistribution {
      shared: SharedTables::new(
        make_table([
          [0.8, 0.1, 0.05, 0.05],
          [0.1, 0.7, 0.1, 0.1],
          [0.05, 0.1, 0.8, 0.05],
          [0.05, 0.05, 0.1, 0.8],
        ]),
        [SharedTable {
          ranges: vec![(2, 10), (18, 24)].into(),
          profiles: make_table([
            [0.5, 0.3, 0.1, 0.1],
            [0.2, 0.6, 0.1, 0.1],
            [0.1, 0.1, 0.7, 0.1],
            [0.1, 0.2, 0.2, 0.5],
          ]),
        }],
      ),
      variable: VarPosMap::default(),
      log_lh: LogLh::new(-12.345),
    };
    msg_a.variable.insert(5, seq[5], &[0.1, 0.6, 0.2, 0.1]);
    msg_a.variable.insert(21, seq[21], &[0.25, 0.25, 0.25, 0.25]);

    let mut msg_b = SparseSeqDistribution {
      shared: SharedTables::new(
        make_table([
          [0.7, 0.1, 0.1, 0.1],
          [0.1, 0.7, 0.1, 0.1],
          [0.1, 0.1, 0.7, 0.1],
          [0.1, 0.1, 0.1, 0.7],
        ]),
        [SharedTable {
          ranges: vec![(6, 15)].into(),
          profiles: make_table([
            [0.4, 0.4, 0.1, 0.1],
            [0.3, 0.5, 0.1, 0.1],
            [0.1, 0.2, 0.6, 0.1],
            [0.2, 0.1, 0.2, 0.5],
          ]),
        }],
      ),
      variable: VarPosMap::default(),
      log_lh: LogLh::new(-7.89),
    };
    msg_b.variable.insert(5, seq[5], &[0.05, 0.8, 0.1, 0.05]);
    msg_b.variable.insert(14, seq[14], &[0.4, 0.3, 0.2, 0.1]);

    let mut events = CandidateSiteEvents::with_capacity(2, 6);
    for pos in [5, 14, 21] {
      events.insert(pos, SiteSlot::State, seq[pos]);
    }
    let sites = events.finish();
    let pi = arr1(&[0.3, 0.2, 0.2, 0.3]);
    let operands = [Operand::multiply(&msg_a), Operand::multiply(&msg_b)];
    let layers = [&msg_a.shared.ranged, &msg_b.shared.ranged];

    let full = combine_messages(
      &comp,
      &operands,
      &sites,
      alphabet,
      Some(&pi),
      &seq,
      group_specs(&layers, &[&[], &[(15, 18)]], &[]),
      FoldTolerance::default(),
      ProfileSpace::Probability,
    )?;
    let scalar = combine_messages_log_lh(
      &comp,
      &operands,
      &sites,
      alphabet,
      Some(&pi),
      &seq,
      group_specs(&layers, &[&[], &[(15, 18)]], &[]),
    )?;
    assert_eq!(
      scalar.value().to_bits(),
      full.log_lh.value().to_bits(),
      "combine_messages_log_lh must be bit-identical to combine_messages().log_lh"
    );

    // Also verify LogProbability Multiply (zero-copy Borrowed LogTables) + Divide recovers msg_a accurately.
    let log_full = combine_messages(
      &comp,
      &operands,
      &sites,
      alphabet,
      None,
      &seq,
      group_specs(&layers, &[&[], &[]], &[]),
      FoldTolerance::default(),
      ProfileSpace::LogProbability,
    )?;
    let div_operands = [
      Operand {
        message: &log_full,
        space: ProfileSpace::LogProbability,
        operation: Operation::Multiply,
      },
      Operand {
        message: &msg_b,
        space: ProfileSpace::Probability,
        operation: Operation::Divide,
      },
    ];
    let div_layers = [&log_full.shared.ranged, &msg_b.shared.ranged];
    let recovered = combine_messages(
      &comp,
      &div_operands,
      &sites,
      alphabet,
      None,
      &seq,
      group_specs(&div_layers, &[&[], &[]], &[]),
      FoldTolerance::default(),
      ProfileSpace::Probability,
    )?;
    let scalar_div = combine_messages_log_lh(
      &comp,
      &div_operands,
      &sites,
      alphabet,
      None,
      &seq,
      group_specs(&div_layers, &[&[], &[]], &[]),
    )?;
    assert_eq!(scalar_div.value().to_bits(), recovered.log_lh.value().to_bits());
    pretty_assert_abs_diff_eq!(recovered.log_lh.value(), msg_a.log_lh.value(), epsilon = 1e-10);

    // Verify scalar scoring records WALK_CENSUS and WALK_NODES (calls, specs, explicit, zero output tables).
    {
      use crate::partition::marginal::sparse::message::{WALK_CENSUS, WALK_NODES, WalkCensus, walk_phase};
      let prev_census = WALK_CENSUS.with(|c| c.borrow_mut().replace(WalkCensus::new()));
      WALK_NODES.with(|n| n.borrow_mut().clear());
      let _ = walk_phase("attachment", 7, || {
        combine_messages_log_lh(
          &comp,
          &operands,
          &sites,
          alphabet,
          Some(&pi),
          &seq,
          group_specs(&layers, &[&[], &[(15, 18)]], &[]),
        )
      })?;
      let census = WALK_CENSUS.with(|c| {
        let taken = c.borrow_mut().take().unwrap_or_default();
        *c.borrow_mut() = prev_census;
        taken
      });
      let summary = census.get(&("attachment", usize::MAX, 1)).copied().unwrap_or_default();
      let total_specs: usize = census
        .iter()
        .filter(|&(&(phase, arity, _), _)| phase == "attachment" && arity != usize::MAX)
        .map(|(_, count)| count.specs)
        .sum();
      assert_eq!(summary.calls, 1);
      assert_eq!(summary.explicit, sites.len());
      assert_eq!(summary.tables, 0);
      assert!(total_specs > 0, "expected attachment walk census to record group specs");
      let node_counts = WALK_NODES.with(|n| n.borrow().get(&("attachment", 7)).copied().unwrap_or_default());
      assert_eq!(node_counts, [1, sites.len(), 0]);
    }

    // Verify larger-alphabet (20-state AA) equivalence within float-reassociation tolerance.
    {
      use crate::alphabet::alphabet::{Alphabet, AlphabetName};
      use treetime_primitives::AsciiChar;
      use treetime_utils::cast::ToF64Exact;
      let aa = Alphabet::new(AlphabetName::AaNoStop)?;
      let n_aa = aa.n_canonical();
      let aa_canon: Vec<AsciiChar> = aa.canonical().collect();
      let aa_seq: Seq = (0..40).map(|i| aa_canon[i % n_aa]).collect();
      let aa_comp = Composition::with_seq(&aa_seq, &aa);
      let make_aa = |diag: f64| {
        let off = (1.0 - diag) / (n_aa - 1).to_f64_exact();
        let mut profiles = SharedProfiles::default();
        for (row_idx, &state) in aa_canon.iter().enumerate() {
          let row = (0..n_aa).map(|j| if j == row_idx { diag } else { off }).collect();
          profiles.insert(state, row);
        }
        profiles
      };
      let msg1 = SparseSeqDistribution {
        shared: SharedTables::new(
          make_aa(0.85),
          [SharedTable {
            ranges: vec![(4, 18)].into(),
            profiles: make_aa(0.5),
          }],
        ),
        variable: VarPosMap::default(),
        log_lh: LogLh::new(-3.0),
      };
      let msg2 = SparseSeqDistribution {
        shared: SharedTables::new(make_aa(0.9), []),
        variable: VarPosMap::default(),
        log_lh: LogLh::new(-2.0),
      };
      let aa_ops = [Operand::multiply(&msg1), Operand::multiply(&msg2)];
      let aa_layers = [&msg1.shared.ranged, &msg2.shared.ranged];
      let aa_sites = CandidateSiteEvents::with_capacity(2, 0).finish();
      let aa_pi = ndarray::Array1::from_elem(n_aa, 1.0 / n_aa.to_f64_exact());
      let full_aa = combine_messages(
        &aa_comp,
        &aa_ops,
        &aa_sites,
        &aa,
        Some(&aa_pi),
        &aa_seq,
        group_specs(&aa_layers, &[&[], &[]], &[]),
        FoldTolerance::default(),
        ProfileSpace::Probability,
      )?;
      let scalar_aa = combine_messages_log_lh(
        &aa_comp,
        &aa_ops,
        &aa_sites,
        &aa,
        Some(&aa_pi),
        &aa_seq,
        group_specs(&aa_layers, &[&[], &[]], &[]),
      )?;
      pretty_assert_abs_diff_eq!(scalar_aa.value(), full_aa.log_lh.value(), epsilon = 1e-12);
    }
    Ok(())
  }

  #[test]
  fn test_polytomy_pass_saturation_matches_dense_and_unclipped_with_unknowns() -> Result<(), Report> {
    use crate::partition::marginal::sparse::vertex::with_saturation_config;
    use std::fmt::Write as _;
    use treetime_utils::interval::range::range_contains;

    let model = make_nonuniform_gtr()?;
    // 20-child polytomy with very short branches (triggers -50 saturation easily), overlapping N/- spans, and
    // per-child mutations, plus a sibling clade so the polytomy is an internal node with both parent & children.
    let children = (0..20)
      .map(|i| format!("c{i}:{}", if i % 5 == 0 { "0.02" } else { "0.0001" }))
      .join(",");
    let tree = format!("(({children})poly:0.01,(o1:0.05,o2:0.05)out:0.05)root;");
    let mut alignment = String::new();
    for i in 0..20 {
      let seq: String = (0..120)
        .map(|pos| {
          if (pos + i * 7) % 53 < 12 {
            'N'
          } else if (pos + i * 11) % 71 < 8 {
            '-'
          } else if pos == (i * 5 + 3) % 120 {
            'C'
          } else {
            'A'
          }
        })
        .collect();
      writeln!(alignment, ">c{i}\n{seq}")?;
    }
    let out_seq = "A".repeat(120);
    writeln!(alignment, ">o1\n{out_seq}\n>o2\n{out_seq}")?;

    let (dense_lh, dense) = run_dense_marginal_with_newick(&tree, &alignment, &model)?;
    let (sat_lh, sat) = run_sparse_marginal_with_newick(&tree, &alignment, &model)?;
    let (no_sat_lh, no_sat) = with_saturation_config(Some(-750.0), false, || {
      run_sparse_marginal_with_newick(&tree, &alignment, &model)
    })?;
    pretty_assert_abs_diff_eq!(sat_lh, dense_lh, epsilon = 1e-7);
    pretty_assert_abs_diff_eq!(sat_lh, no_sat_lh, epsilon = 1e-8);

    // Compare every node's posterior probabilities across all observed sites against both dense and unclipped sparse.
    let parsed = nwk_read(tree.as_bytes())?;
    let alphabet = &*NUC_ALPHABET;
    let keys = sat.likelihood_keys(&parsed.graph)?;
    for node in parsed.graph.get_nodes() {
      let key = node.key();
      let no_data = &sat.node_states[&key].no_data;
      for pos in 0..120 {
        if range_contains(no_data, pos) {
          continue;
        }
        let state = keys[&key][pos];
        if !alphabet.is_canonical(state) {
          continue;
        }
        let sat_p = sat.node_states[&key].profile.profile_at(pos, state).unwrap();
        let no_sat_p = no_sat.node_states[&key].profile.profile_at(pos, state).unwrap();
        let dense_p = dense.node_states[&key].profile.dis.row(pos);
        pretty_assert_abs_diff_eq!(aview1(sat_p), aview1(no_sat_p), epsilon = 1e-7);
        pretty_assert_abs_diff_eq!(aview1(sat_p), dense_p, epsilon = 1e-7);
      }
    }
    Ok(())
  }

  #[test]
  fn test_scalar_product_counters_and_division_error_match_materialized() -> Result<(), Report> {
    use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, SiteSlot};
    use crate::partition::marginal::sparse::message::{Operation, combine_messages_log_lh, with_work_counters};
    use crate::partition::storage::sparse::SharedProfiles;
    use crate::partition::storage::var_pos_map::VarPosMap;
    use treetime_primitives::AsciiChar;

    let alphabet = &*NUC_ALPHABET;
    let gtr = make_nonuniform_gtr()?;
    let sequence = Seq::try_from_str("AAACCCGGGTTTACGT")?;
    let composition = Composition::with_seq(sequence.as_slice(), alphabet);
    let make_profiles = |diag: f64| {
      let off = (1.0 - diag) / 3.0;
      let mut profiles = SharedProfiles::default();
      for (i, state) in alphabet.canonical().enumerate() {
        let mut row = [off; 4];
        row[i] = diag;
        profiles.insert(state, row.into_iter().collect());
      }
      profiles
    };
    let mut msg1 = SparseSeqDistribution {
      shared: SharedTables::new(
        make_profiles(0.88),
        [SharedTable {
          ranges: [(2, 10)].into(),
          profiles: make_profiles(0.55),
        }],
      ),
      variable: VarPosMap::default(),
      log_lh: LogLh::new(-4.2),
    };
    msg1.variable.insert(4, AsciiChar::try_new(b'C')?, &[0.0, 0.7, 0.2, 0.1]);
    let msg2 = SparseSeqDistribution {
      shared: SharedTables::new(make_profiles(0.76), []),
      variable: VarPosMap::default(),
      log_lh: LogLh::new(-2.8),
    };
    let mut events = CandidateSiteEvents::with_capacity(2, 2);
    events.insert(4, SiteSlot::State, AsciiChar::try_new(b'C')?);
    let sites = events.finish();
    let operands = [Operand::multiply(&msg1), Operand::multiply(&msg2)];
    let layers = [&msg1.shared.ranged, &msg2.shared.ranged];

    let (mat, mat_counters) = with_work_counters(|| {
      combine_messages(
        &composition,
        &operands,
        &sites,
        alphabet,
        Some(gtr.pi()),
        &sequence,
        group_specs(&layers, &[&[], &[(8, 12)]], &[]),
        FoldTolerance::default(),
        ProfileSpace::Probability,
      )
    });
    let mat = mat?;
    let (scalar, scalar_counters) = with_work_counters(|| {
      combine_messages_log_lh(
        &composition,
        &operands,
        &sites,
        alphabet,
        Some(gtr.pi()),
        &sequence,
        group_specs(&layers, &[&[], &[(8, 12)]], &[]),
      )
    });
    let scalar = scalar?;

    assert_eq!(scalar.value().to_bits(), mat.log_lh.value().to_bits());
    assert_eq!(scalar_counters.scalar_products, 1);
    assert_eq!(scalar_counters.products, 0);
    assert_eq!(scalar_counters.ranged_tables, 0);
    assert_eq!(scalar_counters.ranged_spans, 0);
    assert_eq!(scalar_counters.explicit_kept, 0);
    assert_eq!(scalar_counters.group_specs, mat_counters.group_specs);
    assert_eq!(scalar_counters.explicit_evals, mat_counters.explicit_evals);

    // Non-finite divided operand returns the same error on both paths.
    let bad_div = SparseSeqDistribution {
      log_lh: LogLh::new(f64::NEG_INFINITY),
      ..msg2.clone()
    };
    let mut div_op = Operand::multiply(&bad_div);
    div_op.operation = Operation::Divide;
    let bad_ops = [Operand::multiply(&msg1), div_op];
    assert!(
      combine_messages_log_lh(&composition, &bad_ops, &sites, alphabet, None, &sequence, []).is_err(),
      "scalar path must reject dividing non-finite log_lh"
    );
    assert!(
      combine_messages(
        &composition,
        &bad_ops,
        &sites,
        alphabet,
        None,
        &sequence,
        [],
        FoldTolerance::default(),
        ProfileSpace::Probability,
      )
      .is_err(),
      "materialized path must reject dividing non-finite log_lh"
    );
    Ok(())
  }

  #[test]
  fn test_saturation_guard_boundaries_and_unbounded_spreads() {
    use crate::partition::marginal::sparse::vertex::{
      DEFAULT_SATURATION_GAP, EXACT_UNDERFLOW_GAP, SaturationGuard, saturated_winner_at,
    };

    // Final product with clipping enabled vs disabled, and exact mode.
    let final_default = SaturationGuard::for_final(FoldTolerance::default(), true);
    assert_eq!(final_default.clip_threshold(), Some(DEFAULT_SATURATION_GAP));
    assert_eq!(final_default.fold_threshold(), None);
    let final_disabled = SaturationGuard::for_final(FoldTolerance::default(), false);
    assert_eq!(final_disabled.clip_threshold(), None);
    let final_exact = SaturationGuard::for_final(FoldTolerance::EXACT, true);
    assert_eq!(final_exact.clip_threshold(), Some(EXACT_UNDERFLOW_GAP));

    // Divisible product: common threshold for clipping and folding, independent switches.
    let div = SaturationGuard::for_divisible(FoldTolerance::default(), 12.5, true, true);
    assert_eq!(div.clip_threshold(), Some(DEFAULT_SATURATION_GAP - 12.5));
    assert_eq!(div.fold_threshold(), Some(DEFAULT_SATURATION_GAP - 12.5));
    assert!(div.allows_reuse(12.5));
    assert!(div.allows_reuse(12.4));
    assert!(!div.allows_reuse(12.500_001));
    assert!(!div.allows_reuse(f64::INFINITY));

    let fold_only = SaturationGuard::for_divisible(FoldTolerance::default(), 10.0, false, true);
    assert_eq!(fold_only.clip_threshold(), None);
    assert_eq!(fold_only.fold_threshold(), Some(DEFAULT_SATURATION_GAP - 10.0));
    assert!(!fold_only.allows_reuse(10.1), "folded hub must still enforce spread margin");

    // Disabled both clipping and folding -> exact hub allows any finite or infinite carried spread.
    let exact_hub = SaturationGuard::for_divisible(FoldTolerance::default(), 5.0, false, false);
    assert_eq!(exact_hub.clip_threshold(), None);
    assert_eq!(exact_hub.fold_threshold(), None);
    assert!(exact_hub.allows_reuse(1000.0));

    // Unbounded / NaN / negative spread must never authorize clipping or folding.
    for bad_spread in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN, -1.0] {
      let guard = SaturationGuard::for_divisible(FoldTolerance::default(), bad_spread, true, true);
      assert_eq!(guard.clip_threshold(), None, "bad spread {bad_spread}");
      assert_eq!(guard.fold_threshold(), None, "bad spread {bad_spread}");
    }

    // Boundary check just below, at, and above threshold on saturated_winner_at.
    let threshold = div.fold_threshold().unwrap();
    assert_eq!(saturated_winner_at(&[0.0, threshold - 1e-9, threshold - 1.0], threshold), Some(0));
    assert_eq!(saturated_winner_at(&[0.0, threshold, threshold - 1.0], threshold), None);
    assert_eq!(saturated_winner_at(&[0.0, threshold + 1e-9, threshold - 1.0], threshold), None);
    assert_eq!(saturated_winner_at(&[-1.0, threshold - 10.0, threshold - 10.0], threshold), None);
  }
}
