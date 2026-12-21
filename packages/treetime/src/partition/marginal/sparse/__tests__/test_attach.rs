#[cfg(test)]
mod tests {
  mod local;

  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::gtr::GTR;
  use crate::optimize::likelihood::evaluate_partitions_log_lh_only;
  use crate::optimize::params::RegraftSettings;
  use crate::optimize::topology::regraft::{edge_event_ranges, regraft_in_partitions};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::alignment_indels::sparse_alignment_groups;
  use crate::partition::marginal::sparse::attach::{AttachLengths, KeyedMessage, KeyedSiteTable, outside_message};
  use crate::partition::marginal::sparse::path_states::{ProfilePath, states_at};
  use crate::partition::marginal::sparse::reconstruct::mark_unknown;
  use crate::partition::marginal::sparse::walk::{Regraft, RegraftWalker, apply_regraft, prunable, regraft_scores};
  use crate::test_utils::{deletion, insertion, make_nonuniform_gtr, profile_node_sequences, run_sparse_marginal};
  use eyre::Report;
  use itertools::{Itertools, izip};
  use rstest::rstest;
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::{AlignmentRecord, AsciiChar, Seq};
  use treetime_utils::{make_report, o, pretty_assert_abs_diff_eq};

  const FULL: RegraftSettings = RegraftSettings {
    min_gain: 0.001,
    max_radius: usize::MAX,
    drop: f64::INFINITY,
    optimize: 0,
    slack: None,
  };
  const NAMES: [&str; 7] = ["A", "B", "C", "D", "E", "F", "G"];

  #[rustfmt::skip]
  #[rstest]
  #[case::below_a_unary_node(          "((A:0.1)U:0.1,B:0.1,C:0.1)root;", "A", false)]
  #[case::unary_node_below_a_polytomy( "((A:0.1)U:0.1,B:0.1,C:0.1)root;", "U", true)]
  #[case::below_a_root_with_two_children("((A:0.1,B:0.1)X:0.1,C:0.1)root;", "X", false)]
  #[case::below_a_binary_node(         "((A:0.1,B:0.1)X:0.1,C:0.1)root;", "A", true)]
  #[trace]
  fn test_prunable_needs_a_sibling_and_two_children_left_at_the_root(
    #[case] newick: &str,
    #[case] subtree: &str,
    #[case] expected: bool,
  ) -> Result<(), Report> {
    let NwkParse { graph, names, .. } = nwk_read(newick.as_bytes())?;
    let edge = graph.get_edges().find(|edge| &names[edge.target()] == subtree).ok_or_else(|| make_report!("No edge into {subtree}"))?.key();
    assert_eq!(expected, prunable(&graph, edge)?);
    Ok(())
  }

  #[test]
  fn test_profile_labels_of_a_missing_parent_prefer_canonical_states() -> Result<(), Report> {
    #[rustfmt::skip]
    let tree = Tree::new(TREE, [
      "ACGTGCGTACGTACGTACGTACGT", "ACGT--GTACGAACGTACGTACGT", "ACGT--GTACGTACGTACCTACGT",
      "ACGTCAGTACGTAGGTACCTACGT", "ACGT--GTACGTAGGTACCTACGA", "TCGT--GTACGTACGTACGTGCGT", "TCGT--GTACGTACGTACGTGCGA",
    ])?;
    let (_, mut parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let node = |name: &str| {
      tree
        .graph
        .get_nodes()
        .find(|node| &tree.names[node.key()] == name)
        .map(|node| node.key())
        .ok_or_else(|| make_report!("No node {name}"))
    };
    let (_, into_a) = tree
      .graph
      .node_parent(node("A")?)?
      .ok_or_else(|| make_report!("A has no parent"))?;
    let partition = &mut parts[0].partition;
    let insertion_into_a = partition.obs_edges.entry(into_a).or_default();
    assert_eq!(
      vec![insertion((4, 6), Seq::try_from_str("GC")?)],
      insertion_into_a.indels
    );
    insertion_into_a.indels = vec![insertion((4, 6), Seq::try_from_str("NC")?)];
    let path = ProfilePath::new(partition, &GraphSchedule::new(&tree.graph)?)?;

    let canonical_letters_of_d_and_a = vec![(4, AsciiChar::try_from_char('C')?), (5, AsciiChar::try_from_char('A')?)];
    assert_eq!(canonical_letters_of_d_and_a, path.frame(node("X")?).sites(&[(4, 6)]));
    Ok(())
  }

  #[test]
  fn test_polytomy_home_score_is_independent_of_sibling_order() -> Result<(), Report> {
    let score = |newick: &str| -> Result<f64, Report> {
      let tree = Tree::new(newick, CLEAN)?;
      let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
      let lengths = branch_lengths_or_zero(&tree.branch_lengths);
      let leaf = tree
        .graph
        .get_leaves()
        .find(|n| &tree.names[n.key()] == "C")
        .ok_or_else(|| make_report!("missing C"))?;
      let (_, edge) = tree
        .graph
        .node_parent(leaf.key())?
        .ok_or_else(|| make_report!("missing parent"))?;
      let params = RegraftSettings {
        min_gain: 1e-3,
        max_radius: 0,
        drop: f64::INFINITY,
        optimize: 3,
        slack: None,
      };
      Ok(regraft_scores(&parts, &tree.graph, &lengths, edge, params)?.optimized[0].log_lh)
    };
    let swapped = POLYTOMIES.replace("A:0.1,B:0.2", "B:0.2,A:0.1");
    pretty_assert_abs_diff_eq!(score(POLYTOMIES)?, score(&swapped)?, epsilon = 1e-9);
    Ok(())
  }
  #[rstest]
  fn test_walk_summary_matches_all_scores(
    #[values(TREE, POLYTOMIES, WIDE)] newick: &str,
    #[values(0, 1, 3)] optimize: usize,
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, SUBTREE_GAP_RUN)?;
    let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let walker = RegraftWalker::new(&parts, &tree.graph, &lengths)?;
    let params = RegraftSettings {
      optimize,
      slack: Some(2),
      ..RegraftSettings::default()
    };
    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, edge)? {
        continue;
      }
      let summary = walker.scores(edge, params, &NoopCancel)?;
      let trace = regraft_scores(&parts, &tree.graph, &lengths, edge, params)?;
      assert_eq!(summary.places, trace.regrafts.len());
      assert_eq!(summary.start.to_bits(), trace.regrafts[0].log_lh.to_bits());
      assert_eq!(summary.optimized_home.to_bits(), trace.optimized[0].log_lh.to_bits());
      let best = trace
        .optimized
        .iter()
        .skip(1)
        .max_by(|a, b| a.log_lh.total_cmp(&b.log_lh));
      let result = |r: &Regraft| (r.edge, r.radius, r.log_lh.to_bits());
      assert_eq!(summary.best.as_ref().map(result), best.map(result));
    }
    Ok(())
  }

  #[test]
  fn test_regraft_acceptance_and_reported_gain() -> Result<(), Report> {
    use crate::partition::marginal::sparse::regraft_round::propose_moves;
    let tree = Tree::new(TREE, CLEAN)?;
    let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let params = RegraftSettings {
      min_gain: 1e-3,
      max_radius: 6,
      drop: 10.0,
      optimize: 3,
      slack: Some(2),
    };
    let proposed = propose_moves(&parts, &tree.graph, &lengths, params, &NoopCancel)?;
    assert!(!proposed.moves.is_empty());
    for chosen in proposed.moves {
      let scores = regraft_scores(&parts, &tree.graph, &lengths, chosen.pruned, params)?;
      let start = scores.regrafts[0].log_lh;
      let home = scores.optimized[0].log_lh.max(start);
      pretty_assert_abs_diff_eq!(chosen.gain, chosen.regraft.log_lh - start, epsilon = 1e-10);
      let threshold = chosen.regraft.log_lh - home + 1e-9;
      let rejected = propose_moves(
        &parts,
        &tree.graph,
        &lengths,
        RegraftSettings {
          min_gain: threshold,
          ..params
        },
        &NoopCancel,
      )?;
      assert!(rejected.moves.iter().all(|other| other.pruned != chosen.pruned));
    }
    Ok(())
  }

  #[test]
  #[ignore = "release benchmark for sparse regrafting"]
  fn benchmark_regraft() -> Result<(), Report> {
    use crate::optimize::topology::regraft::regraft_moves_in_partitions;
    use crate::partition::marginal::sparse::regraft_round::{non_overlapping, propose_moves};
    use std::time::Instant;
    for (tree, case) in [(TREE, CLEAN), (WIDE, SUBTREE_N_RUN), (POLYTOMIES, SUBTREE_GAP_RUN)] {
      let tree = Tree::new(tree, case)?;
      let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
      let lengths = branch_lengths_or_zero(&tree.branch_lengths);
      for optimize in [0, 3] {
        let params = RegraftSettings {
          min_gain: 1e-3,
          max_radius: 6,
          drop: 10.0,
          optimize,
          slack: Some(2),
        };
        let start = Instant::now();
        let mut count = 0;
        for _ in 0..50 {
          let proposed = propose_moves(&parts, &tree.graph, &lengths, params, &NoopCancel)?;
          count += proposed.places;
          std::hint::black_box(proposed);
        }
        let elapsed = start.elapsed();
        let proposed = propose_moves(&parts, &tree.graph, &lengths, params, &NoopCancel)?;
        let chosen = non_overlapping(&tree.graph, proposed.moves)?;
        let (mut graph, mut moved, mut local) = (tree.graph.clone(), lengths.clone(), parts.clone());
        regraft_moves_in_partitions(&mut graph, &mut local, &mut moved, &chosen)?;
        eprintln!(
          "REG {optimize} {count} {} {:?} {:?}",
          elapsed.as_micros(),
          chosen.len(),
          chosen.iter().map(|m| m.gain).collect_vec()
        );
      }
    }
    Ok(())
  }

  const TREE: &str = "(((A:0.1,B:0.2)AB:0.1,(C:0.15,(D:0.1,E:0.2)DE:0.05)CDE:0.1)X:0.05,(F:0.3,G:0.1)FG:0.2)root;";

  const POLYTOMIES: &str = "((A:0.1,B:0.2,C:0.15)ABC:0.1,(D:0.1,E:0.2)DE:0.05,(F:0.3,G:0.1)FG:0.2)root;";

  const WIDE: &str = "((A:0.1,B:0.2,C:0.15,D:0.1,E:0.2)ABCDE:0.1,(F:0.3,G:0.1)FG:0.2)root;";

  type Case = [&'static str; 7];

  #[rustfmt::skip]
  const CLEAN: Case = [
    "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGT", "ACGTTCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const SUBTREE_N_RUN: Case = [
    "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGTNNNNNNGTACGTACCTACGT",
    "ACGTTCGTACNNNNNTACCTACGT", "NNNNTCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const SUBTREE_GAP_RUN: Case = [
    "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGT------GTACGTACCTACGT",
    "ACGTTCGTAC-----TACCTACGT", "----TCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const TARGET_WITHOUT_DATA: Case = [
    "ACGTNNNNNCGTACGTACGTACGT", "ACGTNNNNNCGAACGTACGTACGT", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGA", "ACGTTCGTACGTAGGTACCTACGA", "TCGTACGT------GTACGTGCGT", "TCGTACGTAC-----TACGTGCGA",
  ];
  #[rustfmt::skip]
  const CLADE_N_RUN: Case = [
    "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGTNNNNNNGTACGTACCTACGT",
    "ACGTNNNNNNGTAGGTACCTACGT", "ACGTNNNNNNGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const DATA_ONLY_IN_SUBTREE: Case = [
    "ACGTACGTACGTACGTACGTNNNN", "ACGTACGTACGAACGTACGTNNNN", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGA", "ACGTTCGTACGTAGGTACCTACTA", "TCGTACGTACGTACGTACGT----", "TCGTACGTACGTACGTACGTNN--",
  ];
  #[rustfmt::skip]
  const GAPPED_ANCESTOR: Case = [
    "ACGT----ACGTACGTACGTACGT", "ACGT----ACGAACGTACGTACGT", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGT", "ACGTTCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGT----ACGTGCGA",
  ];
  #[rustfmt::skip]
  const ROOT_GAP: Case = [
    "----ACGTACGTACGTACGTACGT", "----ACGTACGAACGTACGTACGT", "AAAATCGTACGTACGTACCTACGT",
    "----TCGTACGTAGGTACCTACGT", "----TCGTACGTAGGTACCTACGA", "TTTTACGTACGTACGTACGTGCGT", "----ACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const REAPPEARING: Case = [
    "----ACGTACGTACGTACGTACGT", "----ACGTACGAACGTACGTACGT", "----TCGTACGTACGTACCTACGT",
    "AAAATCGTACGTAGGTACCTACGT", "AAAATCGTACGTAGGTACCTACGA", "TTTTACGTACGTACGTACGTGCGT", "TTTTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const AMBIGUOUS: Case = [
    "ACGTACGTRCGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGTTCGTACGTACYTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGT", "ACGTTCGTACGTAGGTASCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTKCGA",
  ];
  #[rustfmt::skip]
  const THREE_STATES_AT_THE_ROOT: Case = [
    "CCGTACGTACGTACGTACGTACGT", "CCGTACGTACGAACGTACGTACGT", "CCGTTCGTACGTACGTACCTACGT",
    "CCGTTCGTACGTAGGTACCTACGT", "CCGTTCGTACGTAGGTACCTACGA", "ACGTACGTACGTACGTACGTGCGT", "GCGTACGTACGTACGTACGTGCGA",
  ];

  #[rstest]
  fn test_gap_and_unknown_scores_at_identical_placements(
    #[values(SUBTREE_GAP_RUN, GAPPED_ANCESTOR, REAPPEARING, ROOT_GAP)] case: Case,
    #[values(TREE, POLYTOMIES, WIDE)] newick: &str,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
  ) -> Result<(), Report> {
    let gaps = Tree::new(newick, case)?;
    let masked = case.map(|seq| seq.replace('-', "N"));
    let missing = masked.each_ref().map(String::as_str);
    let unknown = Tree::new(newick, missing)?;
    let (_, g) = split.reconstruct(&gaps, &gaps.branch_lengths)?;
    let (_, n) = split.reconstruct(&unknown, &unknown.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&gaps.branch_lengths);
    let params = RegraftSettings {
      min_gain: 1e-3,
      max_radius: usize::MAX,
      drop: f64::INFINITY,
      optimize: 0,
      slack: None,
    };
    for edge in gaps.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&gaps.graph, edge)? {
        continue;
      }
      let a = regraft_scores(&g, &gaps.graph, &lengths, edge, params)?;
      let b = regraft_scores(&n, &unknown.graph, &lengths, edge, params)?;
      assert_eq!(a.regrafts.len(), b.regrafts.len());
      for (x, y) in izip!(a.regrafts, b.regrafts) {
        assert_eq!((x.edge, x.radius), (y.edge, y.radius));
        pretty_assert_abs_diff_eq!(x.log_lh, y.log_lh, epsilon = 1e-9);
      }
    }
    Ok(())
  }

  #[rstest]
  fn test_gap_and_unknown_regraft_decisions(
    #[values(TREE, POLYTOMIES, WIDE)] newick: &str,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
    #[values(SUBTREE_GAP_RUN, GAPPED_ANCESTOR, REAPPEARING, ROOT_GAP)] case: Case,
  ) -> Result<(), Report> {
    use crate::partition::marginal::sparse::regraft_round::{non_overlapping, propose_moves};
    let decisions = |input: [&str; 7]| -> Result<_, Report> {
      let tree = Tree::new(newick, input)?;
      let (_, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
      let lengths = branch_lengths_or_zero(&tree.branch_lengths);
      let params = RegraftSettings {
        min_gain: 1e-3,
        max_radius: 6,
        drop: f64::INFINITY,
        optimize: 3,
        slack: Some(2),
      };
      let mut places = vec![];
      for edge in tree.graph.get_edges().map(|e| e.key()) {
        if prunable(&tree.graph, edge)? {
          let scores = regraft_scores(&parts, &tree.graph, &lengths, edge, params)?;
          places.extend(scores.regrafts.iter().map(|r| (edge, r.edge, r.radius)));
        }
      }
      let proposed = propose_moves(&parts, &tree.graph, &lengths, params, &NoopCancel)?;
      let chosen = non_overlapping(&tree.graph, proposed.moves)?;
      Ok((
        places,
        chosen.into_iter().map(|m| (m.pruned, m.regraft.edge)).collect_vec(),
      ))
    };
    let masked = case.map(|seq| seq.replace('-', "N"));
    let (gap_places, gap_moves) = decisions(case)?;
    let (unknown_places, unknown_moves) = decisions(masked.each_ref().map(String::as_str))?;
    assert_eq!(gap_places, unknown_places);
    assert_eq!(gap_moves, unknown_moves);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_reattach_at_the_own_place_gives_the_tree_likelihood(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
    #[values((TREE, 10), (POLYTOMIES, 10), (WIDE, 7))] (newick, n_prunable): (&str, usize),
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, case)?;
    let (expected, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);

    let mut reattached = 0;
    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, edge)? {
        continue;
      }
      let params = RegraftSettings { max_radius: 0, optimize: 0, ..FULL };
      let regrafts = regraft_scores(&parts, &tree.graph, &lengths, edge, params)?.regrafts;
      assert_eq!(1, regrafts.len());
      let actual = regrafts[0].log_lh;
      pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-9);
      reattached += 1;
    }
    assert_eq!(reattached, n_prunable);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_edge_event_ranges_hold_every_difference_of_the_end_sequences(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
  ) -> Result<(), Report> {
    let tree = Tree::new(TREE, case)?;
    let (_, reconstruction) = run_sparse_marginal(&tree.graph, &tree.branch_lengths, &tree.names, &tree.aln, make_nonuniform_gtr()?)?;

    let alphabet = &reconstruction.partition.alphabet;
    let sequences = reconstruction.fitch_sequences(&tree.graph)?;
    let sequence_of = |node| mark_unknown((*sequences[&node]).clone(), &reconstruction.partition.obs_nodes[&node], alphabet);
    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, child) = tree.graph.edge_endpoints(edge)?;
      let parent_sequence = &sequence_of(parent);
      let child_sequence = &sequence_of(child);
      let expected = (0..child_sequence.len()).filter(|&pos| parent_sequence[pos] != child_sequence[pos]).collect_vec();
      let ranges = edge_event_ranges(&reconstruction.partition, &tree.graph, edge)?;
      let actual = expected.iter().copied().filter(|&pos| ranges.iter().any(|&(start, end)| (start..end).contains(&pos))).collect_vec();
      assert_eq!(expected, actual, "edge into {}", &tree.names[child]);
    }
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_walk_scores_equal_the_regrafted_tree_likelihood(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, REAPPEARING, ROOT_GAP, AMBIGUOUS)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
    #[values((TREE, 82), (POLYTOMIES, 75), (WIDE, 52))] (newick, n_regrafts): (&str, usize),
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, case)?;
    let (_, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let params = FULL;

    let mut regrafted = 0;
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, pruned)? {
        continue;
      }
      for regraft in regraft_scores(&parts, &tree.graph, &lengths, pruned, params)?.regrafts {
        if regraft.radius == 0 {
          continue;
        }
        let other = Tree::new(&regrafted_newick(&tree, &lengths, pruned, &regraft)?, case)?;
        let (expected, _) = split.reconstruct(&other, &other.branch_lengths)?;
        pretty_assert_abs_diff_eq!(expected, regraft.log_lh, epsilon = 1e-9);
        regrafted += 1;
      }
    }
    assert_eq!(regrafted, n_regrafts);
    Ok(())
  }

  #[test]
  fn test_sibling_score_at_a_wide_node_equals_the_regrafted_tree_likelihood() -> Result<(), Report> {
    let per_side = 131;
    let tips = (0..per_side)
      .map(|i| (format!("a{i}"), "AAAAA"))
      .chain([(o!("sx"), "ATTTT"), (o!("sy"), "ATTTT")])
      .chain((0..per_side).map(|i| (format!("c{i}"), "CAAAA")))
      .collect_vec();
    let star = format!(
      "({})root;",
      tips.iter().map(|(name, _)| format!("{name}:0.01")).join(",")
    );
    let joined = star.replace("sx:0.01,sy:0.01", "(sy:0.005,sx:0.01):0.005");
    let reconstruct = |newick: &str| -> Result<_, Report> {
      let NwkParse {
        graph,
        branch_lengths,
        names,
        ..
      } = nwk_read(newick.as_bytes())?;
      let fasta = tips.iter().map(|(name, seq)| format!(">{name}\n{seq}\n")).join("");
      let aln = fasta_read(fasta.as_bytes(), &crate::alphabet::alphabet::Alphabet::default())?
        .into_iter()
        .map(AlignmentRecord::from)
        .collect_vec();
      let (log_lh, reconstruction) =
        run_sparse_marginal(&graph, &branch_lengths, &names, &aln, jc69(JC69Params::default())?)?;
      Ok((log_lh, reconstruction, graph, branch_lengths, names))
    };
    let (_, reconstruction, graph, branch_lengths, names) = reconstruct(&star)?;
    let edge_into = |name: &str| {
      graph
        .get_edges()
        .find(|edge| &names[edge.target()] == name)
        .map(|edge| edge.key())
        .ok_or_else(|| make_report!("No edge into {name}"))
    };
    let (pruned, target) = (edge_into("sx")?, edge_into("sy")?);
    let params = WalkParams {
      max_radius: 1,
      optimize: 0,
      drop: f64::INFINITY,
      slack: None,
    };

    let actual = regraft_scores(
      &[reconstruction],
      &graph,
      &branch_lengths_or_zero(&branch_lengths),
      pruned,
      params,
    )?
    .regrafts
    .into_iter()
    .find(|regraft| regraft.edge == target)
    .ok_or_else(|| make_report!("sy is not a place"))?
    .log_lh;

    let (expected, ..) = reconstruct(&joined)?;
    pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_optimized_regrafts_improve_and_equal_the_regrafted_tree_likelihood(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
    #[values((TREE, 40), (POLYTOMIES, 40), (WIDE, 28))] (newick, n_optimized): (&str, usize),
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, case)?;
    let (_, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let params = RegraftSettings { max_radius: usize::MAX, optimize: 3, ..FULL };

    let mut optimized = 0;
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, pruned)? {
        continue;
      }
      let scores = regraft_scores(&parts, &tree.graph, &lengths, pruned, params)?;
      assert_eq!(0, scores.optimized[0].radius);
      for regraft in &scores.optimized {
        let start = scores.regrafts.iter().find(|start| start.edge == regraft.edge).ok_or_else(|| make_report!("No start"))?;
        assert!(regraft.log_lh >= start.log_lh - 1e-9, "{} < {}", regraft.log_lh, start.log_lh);
        let other = Tree::new(&regrafted_newick(&tree, &lengths, pruned, regraft)?, case)?;
        let (expected, _) = split.reconstruct(&other, &other.branch_lengths)?;
        pretty_assert_abs_diff_eq!(expected, regraft.log_lh, epsilon = 1e-9);

        let (mut graph, mut moved) = (tree.graph.clone(), lengths.clone());
        apply_regraft(&mut graph, &mut moved, pruned, regraft)?;
        let mut names = tree.names.clone();
        for node in graph.get_nodes().map(|node| node.key()).filter(|node| node.as_usize() >= tree.graph.num_nodes()) {
          names.name_new_node(node);
        }
        let moved = moved.iter().map(|(edge, &length)| (edge, Some(length))).collect();
        let applied = Tree { graph, names, branch_lengths: moved, ..Tree::new(newick, case)? };
        let (applied, _) = split.reconstruct(&applied, &applied.branch_lengths)?;
        pretty_assert_abs_diff_eq!(expected, applied, epsilon = 1e-9);
        optimized += 1;
      }
    }
    assert_eq!(optimized, n_optimized);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_regrafts_applied_to_the_partitions_give_the_likelihood_of_the_rebuilt_partitions(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
    #[values((TREE, 82), (POLYTOMIES, 75), (WIDE, 52))] (newick, n_regrafts): (&str, usize),
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, case)?;
    let (_, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let params = FULL;

    let mut applied = 0;
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, pruned)? {
        continue;
      }
      for regraft in regraft_scores(&parts, &tree.graph, &lengths, pruned, params)?.regrafts {
        if regraft.radius == 0 {
          continue;
        }
        let (mut graph, mut moved, mut local) = (tree.graph.clone(), lengths.clone(), parts.clone());
        let groups = sparse_alignment_groups(&local)?;
    regraft_in_partitions(&mut graph, &mut local, &groups, &mut moved, pruned, &regraft)?;
        for (original, repaired) in izip!(&parts, &local) {
          for (key, obs) in &repaired.partition.obs_nodes {
            if graph.is_leaf(key) {
              assert_eq!(obs.fitch, original.partition.obs_nodes[&key].fitch);
            } else {
              assert!(obs.fitch.variable.is_empty());
            }
          }
        }
        let updated = local
          .into_iter()
          .map(|part| part.reconcile_node_states(&graph).marginal_update(&graph, &moved, &NoopCancel))
          .collect::<Result<Vec<_>, Report>>()?;
        let actual: f64 = updated.iter().map(|(_, lh)| lh.value()).sum();

        let mut names = tree.names.clone();
        for node in graph.get_nodes().map(|node| node.key()).filter(|node| node.as_usize() >= tree.graph.num_nodes()) {
          names.name_new_node(node);
        }
        let moved = moved.iter().map(|(edge, &length)| (edge, Some(length))).collect();
        let rebuilt = Tree { graph, names, branch_lengths: moved, ..Tree::new(newick, case)? };
        let (expected, fresh) = split.reconstruct(&rebuilt, &rebuilt.branch_lengths)?;
        for ((part, _), reference) in izip!(&updated, &fresh) {
          for (edge, message) in &part.edges.backward {
            assert_eq!(message.child_no_data, reference.edges.backward[&edge].child_no_data);
          }
        }
        pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-9);
        applied += 1;
      }
    }
    assert_eq!(n_regrafts, applied);
    Ok(())
  }

  #[test]
  fn test_regraft_records_indels_only_where_both_ends_have_data() -> Result<(), Report> {
    let tree = Tree::new(TREE, ["AN-", "AAA", "A-A", "AAA", "AAA", "AAA", "AAA"])?;
    let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let edge_into = |graph: &Graph, name: &str| {
      graph
        .get_edges()
        .find(|edge| &tree.names[edge.target()] == name)
        .map(|edge| edge.key())
        .ok_or_else(|| make_report!("No edge into {name}"))
    };
    let pruned = edge_into(&tree.graph, "A")?;
    let target = edge_into(&tree.graph, "C")?;
    let params = RegraftSettings {
      min_gain: 1e-3,
      max_radius: usize::MAX,
      drop: f64::INFINITY,
      optimize: 0,
      slack: None,
    };
    let regraft = regraft_scores(&parts, &tree.graph, &lengths, pruned, params)?
      .regrafts
      .into_iter()
      .find(|regraft| regraft.edge == target)
      .ok_or_else(|| make_report!("C is not a place"))?;
    let (mut graph, mut moved, mut local) = (tree.graph.clone(), lengths, parts);
    let groups = sparse_alignment_groups(&local)?;
    regraft_in_partitions(&mut graph, &mut local, &groups, &mut moved, pruned, &regraft)?;

    let deletion_of_the_site_with_data = vec![deletion((2, 3), Seq::try_from_str("A")?)];
    assert_eq!(
      deletion_of_the_site_with_data,
      local[0].partition.obs_edges[&edge_into(&graph, "A")?].indels
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_walk_over_partitions_of_one_model_equals_the_walk_over_the_whole(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values((TREE, 92), (POLYTOMIES, 85), (WIDE, 59))] (newick, n_compared): (&str, usize),
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, case)?;
    let (whole_log_lh, whole) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let (split_log_lh, split) = Split::CodonPositionsOneModel.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    pretty_assert_abs_diff_eq!(whole_log_lh, split_log_lh, epsilon = 1e-9);
    let params = RegraftSettings { max_radius: usize::MAX, optimize: 3, ..FULL };

    let mut compared = 0;
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, pruned)? {
        continue;
      }
      let expected = regraft_scores(&whole, &tree.graph, &lengths, pruned, params)?;
      let actual = regraft_scores(&split, &tree.graph, &lengths, pruned, params)?;
      assert_eq!(expected.regrafts.len(), actual.regrafts.len());
      for (expected, actual) in izip!(&expected.regrafts, &actual.regrafts) {
        assert_eq!((expected.edge, expected.radius), (actual.edge, actual.radius));
        pretty_assert_abs_diff_eq!(expected.log_lh, actual.log_lh, epsilon = 1e-9);
        compared += 1;
      }
      assert_eq!(expected.optimized.len(), actual.optimized.len());
      for (expected, actual) in izip!(&expected.optimized, &actual.optimized) {
        assert_eq!(expected.edge, actual.edge);
        pretty_assert_abs_diff_eq!(expected.log_lh, actual.log_lh, epsilon = 1e-9);
      }
    }
    assert_eq!(compared, n_compared);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_parsimony_filter_scores_the_places_within_the_slack_of_the_best(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, REAPPEARING, ROOT_GAP, AMBIGUOUS, THREE_STATES_AT_THE_ROOT)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
    #[values(TREE, POLYTOMIES, WIDE)] newick: &str,
    #[values(0, 1, 2, usize::MAX)] slack: usize,
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, case)?;
    let (_, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let schedule = GraphSchedule::new(&tree.graph)?;
    let sequences = parts.iter().map(|part| profile_node_sequences(&part.partition, &schedule, &part.node_states)).collect::<Result<Vec<_>, Report>>()?;
    let full = FULL;

    let (mut kept, mut walked) = (0, 0);
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, pruned)? {
        continue;
      }
      let (parent, subtree) = tree.graph.edge_endpoints(pruned)?;
      let cost = |above: GraphNodeKey, below: Option<GraphNodeKey>| -> usize {
        izip!(&parts, &sequences)
          .map(|(part, sequences)| {
            let no_data = &part.edges.backward[&pruned].child_no_data;
            let own = &sequences[&subtree];
            (0..own.len())
              .filter(|&pos| {
                own[pos] != sequences[&above][pos]
                  && own[pos] != sequences[&below.unwrap_or(above)][pos]
                  && !no_data.iter().any(|&(start, end)| (start..end).contains(&pos))
              })
              .count()
          })
          .sum()
      };
      let joined = schedule.children(parent).len() == 2;
      let sibling = schedule.children(parent).iter().map(|&(child, _)| child).find(|&child| child != subtree).ok_or_else(|| make_report!("No sibling"))?;
      let root = schedule.roots()[0];
      let root_children = schedule.children(root).iter().map(|&(child, _)| if child == parent && joined { sibling } else { child }).filter(|&child| child != subtree).collect_vec();
      let root_pair = match root_children.as_slice() { &[left, right] => Some((left, right)), _ => None };
      let all = regraft_scores(&parts, &tree.graph, &lengths, pruned, full)?.regrafts;
      let costs = all
        .iter()
        .filter(|regraft| regraft.radius > 0)
        .map(|regraft| {
          let (above, below) = tree.graph.edge_endpoints(regraft.edge)?;
          let endpoints = root_pair.filter(|_| above == root).unwrap_or((above, below));
          Ok((regraft, cost(endpoints.0, Some(endpoints.1))))
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let grandparent = schedule.parents(parent).first().map(|&(above, _)| above);
      let home_on_root_pair = parent == root || (joined && grandparent == Some(root));
      let home = match (root_pair.filter(|_| home_on_root_pair), grandparent.filter(|_| joined)) {
        (Some((left, right)), _) => cost(left, Some(right)),
        (None, Some(grandparent)) => cost(grandparent, Some(sibling)),
        (None, None) => cost(parent, None),
      };
      let best = costs.iter().map(|&(_, cost)| cost).fold(home, usize::min);
      let expected = all
        .iter()
        .filter(|regraft| regraft.radius == 0)
        .chain(costs.iter().filter(|&&(_, cost)| cost <= best.saturating_add(slack)).map(|&(regraft, _)| regraft))
        .map(|regraft| (regraft.edge, regraft.radius, regraft.log_lh))
        .sorted_by_key(|&(edge, radius, _)| (radius, edge))
        .collect_vec();
      let actual = regraft_scores(&parts, &tree.graph, &lengths, pruned, RegraftSettings { slack: Some(slack), ..full })?
        .regrafts
        .iter()
        .map(|regraft| (regraft.edge, regraft.radius, regraft.log_lh))
        .sorted_by_key(|&(edge, radius, _)| (radius, edge))
        .collect_vec();
      assert_eq!(expected.len(), actual.len(), "pruned {}", &tree.names[subtree]);
      for (expected, actual) in izip!(&expected, &actual) {
        assert_eq!((expected.0, expected.1), (actual.0, actual.1));
        pretty_assert_abs_diff_eq!(expected.2, actual.2, epsilon = 1e-9);
      }
      kept += actual.len();
      walked += all.len();
    }
    assert_eq!(slack == usize::MAX, kept == walked);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_outside_message_holds_the_parent_posterior_at_every_site_without_data_below(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values(TREE, POLYTOMIES, WIDE)] newick: &str,
  ) -> Result<(), Report> {
    let tree = Tree::new(newick, case)?;
    let (_, reconstruction) = run_sparse_marginal(&tree.graph, &tree.branch_lengths, &tree.names, &tree.aln, make_nonuniform_gtr()?)?;
    let schedule = GraphSchedule::new(&tree.graph)?;
    let states = ProfilePath::new(&reconstruction.partition, &schedule)?;

    let mut checked = 0;
    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, child) = tree.graph.edge_endpoints(edge)?;
      let outside = outside_message(&reconstruction, parent, edge)?;
      let no_data = &reconstruction.edges.backward[&edge].child_no_data;
      let parent_state = &reconstruction.node_states[&parent];
      for (pos, state) in states_at(&states.frame(parent), no_data) {
        let expected = parent_state.posterior_at(pos, state).map(|posterior| posterior.dis.to_vec());
        let actual = outside.profile_at(pos, state).map(<[f64]>::to_vec);
        assert_eq!(expected, actual, "site {pos} below {} in state {state}", &tree.names[child]);
        checked += 1;
      }
    }
    assert_eq!(case == CLEAN || case == AMBIGUOUS, checked == 0);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_keyed_site_table_contribution_follows_the_tree_likelihood_in_the_edge_length(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
  ) -> Result<(), Report> {
    let tree = Tree::new(TREE, case)?;
    let (expected_at_start, reconstruction) = run_sparse_marginal(&tree.graph, &tree.branch_lengths, &tree.names, &tree.aln, make_nonuniform_gtr()?)?;
    let gtr = make_nonuniform_gtr()?;
    let schedule = GraphSchedule::new(&tree.graph)?;
    let states = ProfilePath::new(&reconstruction.partition, &schedule)?;

    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, child) = tree.graph.edge_endpoints(edge)?;
      let backward = &reconstruction.edges.backward[&edge];
      let outside = outside_message(&reconstruction, parent, edge)?;
      let key = states.changes(edge).iter().map(|&(pos,from,_)| (pos,from)).collect_vec();
      let table = KeyedSiteTable::new(
        &states.frame(child),
        &[
          KeyedMessage { message: &outside, key: &key, no_data: &[] },
          KeyedMessage { message: &backward.msg_to_parent, key: &[], no_data: &backward.child_no_data },
        ],
        &reconstruction.partition.alphabet,
      )?;
      let contribution = table.contribution(&gtr, table.at(0), table.at(1));
      let length = tree.branch_lengths[&edge].unwrap_or_default();
      let mut longer = tree.branch_lengths.clone();
      longer.insert(edge, Some(3.0 * length + 0.01));
      let (expected_longer, _) = run_sparse_marginal(&tree.graph, &longer, &tree.names, &tree.aln, make_nonuniform_gtr()?)?;
      let actual = evaluate_partitions_log_lh_only(std::slice::from_ref(&contribution), 3.0 * length + 0.01)?.value()
        - evaluate_partitions_log_lh_only(std::slice::from_ref(&contribution), length)?.value();
      pretty_assert_abs_diff_eq!(expected_longer - expected_at_start, actual, epsilon = 1e-9);
    }
    Ok(())
  }

  fn regrafted_newick(
    tree: &Tree,
    lengths: &EdgeMap<f64>,
    pruned: GraphEdgeKey,
    regraft: &Regraft,
  ) -> Result<String, Report> {
    struct Writer<'a> {
      tree: &'a Tree,
      lengths: &'a EdgeMap<f64>,
      pruned: GraphEdgeKey,
      regraft: &'a Regraft,
    }
    impl Writer<'_> {
      fn children(&self, node: GraphNodeKey) -> Vec<(GraphNodeKey, GraphEdgeKey)> {
        let graph = &self.tree.graph;
        graph.children_keys_of(graph.get_node(node).unwrap()).collect_vec()
      }
      fn binary(&self) -> bool {
        let (parent, _) = self.tree.graph.edge_endpoints(self.pruned).unwrap();
        self.children(parent).len() == 2
      }
      fn edge(&self, node: GraphNodeKey, edge: GraphEdgeKey, length: f64) -> String {
        let (parent, subtree) = self.tree.graph.edge_endpoints(self.pruned).unwrap();
        if node == parent && self.binary() {
          let (sibling, sibling_edge) = self
            .children(parent)
            .into_iter()
            .find(|&(child, _)| child != subtree)
            .unwrap();
          return self.edge(sibling, sibling_edge, length + self.lengths[&sibling_edge]);
        }
        if edge == self.regraft.edge && self.regraft.radius == 0 && !self.binary() {
          return format!("{}:{}", self.node(node), self.regraft.lengths.to_child);
        }
        if edge == self.regraft.edge {
          let AttachLengths {
            to_parent,
            to_child,
            to_subtree,
          } = self.regraft.lengths;
          return format!(
            "({}:{to_child},{}:{to_subtree}):{to_parent}",
            self.node(node),
            self.node(subtree)
          );
        }
        format!("{}:{length}", self.node(node))
      }
      fn node(&self, node: GraphNodeKey) -> String {
        let children = self.children(node);
        if children.is_empty() {
          return self.tree.names[node].to_string();
        }
        let (parent, subtree) = self.tree.graph.edge_endpoints(self.pruned).unwrap();
        let detached = node == parent && !self.binary();
        let mut inner = children
          .iter()
          .filter(|&&(child, _)| !(detached && child == subtree))
          .map(|&(child, edge)| self.edge(child, edge, self.lengths[&edge]))
          .collect_vec();
        if detached && self.regraft.radius == 0 {
          inner.push(format!("{}:{}", self.node(subtree), self.regraft.lengths.to_subtree));
        }
        format!("({})", inner.join(","))
      }
    }
    let root = tree
      .graph
      .get_roots()
      .next()
      .map(|root| root.key())
      .ok_or_else(|| make_report!("No root"))?;
    Ok(format!(
      "{};",
      Writer {
        tree,
        lengths,
        pruned,
        regraft
      }
      .node(root)
    ))
  }

  #[derive(Clone, Copy, Debug)]
  enum Split {
    Whole,
    CodonPositions,
    CodonPositionsOneModel,
  }

  impl Split {
    fn parts(self) -> Result<Vec<(fn(usize) -> bool, GTR)>, Report> {
      Ok(match self {
        Self::Whole => vec![(|_| true, make_nonuniform_gtr()?)],
        Self::CodonPositions => {
          let mut third = jc69(JC69Params::default())?;
          third.set_mu(2.5)?;
          vec![
            (|pos| pos % 3 != 2, make_nonuniform_gtr()?),
            (|pos| pos % 3 == 2, third),
          ]
        },
        Self::CodonPositionsOneModel => {
          vec![
            (|pos| pos % 3 != 2, make_nonuniform_gtr()?),
            (|pos| pos % 3 == 2, make_nonuniform_gtr()?),
          ]
        },
      })
    }

    fn reconstruct(
      self,
      tree: &Tree,
      branch_lengths: &EdgeMap<Option<f64>>,
    ) -> Result<(f64, Vec<SparseReconstruction>), Report> {
      let parts = self
        .parts()?
        .into_iter()
        .map(|(sites, gtr)| {
          let aln = tree.aln.iter().map(|record| columns(record, sites)).collect_vec();
          Ok(run_sparse_marginal(&tree.graph, branch_lengths, &tree.names, &aln, gtr)?.1)
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let total_length = parts.iter().map(|part| part.partition.length).sum();
      let lengths = branch_lengths_or_zero(branch_lengths);
      let updated = parts
        .into_iter()
        .map(|mut part| {
          part.partition.total_length = total_length;
          part.marginal_update(&tree.graph, &lengths, &NoopCancel)
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let total = updated.iter().map(|(_, log_lh)| log_lh.value()).sum();
      Ok((total, updated.into_iter().map(|(part, _)| part).collect()))
    }
  }

  fn columns(record: &AlignmentRecord, sites: fn(usize) -> bool) -> AlignmentRecord {
    let seq = record
      .seq
      .iter()
      .enumerate()
      .filter(|&(pos, _)| sites(pos))
      .map(|(_, &state)| state)
      .collect();
    AlignmentRecord { seq, ..record.clone() }
  }

  struct Tree {
    graph: Graph,
    names: NodeNames,
    branch_lengths: EdgeMap<Option<f64>>,
    aln: Vec<AlignmentRecord>,
  }

  impl Tree {
    fn new(newick: &str, case: [&str; 7]) -> Result<Self, Report> {
      let NwkParse {
        graph,
        branch_lengths,
        names,
        ..
      } = nwk_read(newick.as_bytes())?;
      let leaves = graph
        .get_leaves()
        .map(|leaf| names[leaf.key()].to_owned())
        .collect_vec();
      let fasta = izip!(NAMES, case)
        .filter(|(name, _)| leaves.iter().any(|leaf| leaf == name))
        .map(|(name, seq)| format!(">{name}\n{seq}\n"))
        .join("");
      let aln = fasta_read(fasta.as_bytes(), &crate::alphabet::alphabet::Alphabet::default())?
        .into_iter()
        .map(AlignmentRecord::from)
        .collect();
      Ok(Self {
        graph,
        names,
        branch_lengths,
        aln,
      })
    }
  }
}
