#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::gtr::GTR;
  use crate::optimize::likelihood::evaluate_partitions_log_lh_only;
  use crate::optimize::params::RegraftSettings;
  use crate::optimize::topology::regraft::{edge_event_ranges, regraft_in_partitions};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::attach::{AttachLengths, KeyedMessage, KeyedSiteTable, outside_message};
  use crate::partition::marginal::sparse::path_states::{ProfilePath, states_at};
  use crate::partition::marginal::sparse::reconstruct::mark_unknown;
  use crate::partition::marginal::sparse::walk::local::{Score, Screen};
  use crate::partition::marginal::sparse::walk::{Regraft, RegraftWalker, apply_regraft, prunable, regraft_scores};
  use crate::test_utils::{
    NUC_ALPHABET, make_nonuniform_gtr, profile_node_sequences, run_sparse_marginal, sparse_log_lh_accuracy,
  };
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
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::{make_report, pretty_assert_abs_diff_eq};

  const FULL: RegraftSettings = RegraftSettings {
    min_gain: 0.001,
    max_radius: usize::MAX,
    drop: f64::INFINITY,
    optimize: 0,
    slack: None,
  };
  const NAMES: [&str; 7] = ["A", "B", "C", "D", "E", "F", "G"];

  fn compare_local(
    screen: &mut Screen<'_>,
    parts: &[SparseReconstruction],
    graph: &Graph,
    lengths: &EdgeMap<f64>,
    edge: GraphEdgeKey,
  ) -> Result<Vec<(Regraft, Score)>, Report> {
    let reference = regraft_scores(parts, graph, lengths, edge, FULL)?.regrafts;
    let targets = reference.iter().skip(1).map(|r| r.edge).collect_vec();
    let scores = screen.scores(edge, &targets)?;
    assert_eq!(reference.len(), scores.len());
    Ok(reference.into_iter().zip(scores).collect())
  }

  #[test]
  fn test_local_only_observation_uses_equilibrium_without_marginal_pass() -> Result<(), Report> {
    use crate::partition::fitch::passes::create_fitch_partition;
    use crate::test_utils::leaf_seq_inputs;
    let tree = Tree::new(TREE, ["GNNN", "NNNN", "----", "NNNN", "NNNN", "NNNN", "NNNN"])?;
    let fitch = create_fitch_partition(
      &tree.graph,
      NUC_ALPHABET.clone(),
      leaf_seq_inputs(&tree.graph, &tree.names, tree.aln),
      &NoopCancel,
    )?;
    let (partition, _) = fitch.into_marginal_sparse(&tree.graph)?;
    let model = make_nonuniform_gtr()?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let mut screen = Screen::new(&tree.graph, &lengths, [(&partition, &model)])?;
    let edge = |name: &str| {
      let leaf = tree.graph.get_leaves().find(|n| &tree.names[n.key()] == name).unwrap();
      tree.graph.node_parent(leaf.key()).unwrap().unwrap().1
    };
    let targets = [edge("C"), edge("D"), edge("G")];
    for s in screen.scores(edge("A"), &targets)? {
      assert_eq!(s.fixed + s.explicit, 1);
      pretty_assert_abs_diff_eq!(s.conditional, model.pi()[2].ln(), epsilon = 1e-10);
    }
    for s in screen.scores(edge("B"), &targets)? {
      assert_eq!(s.fixed + s.explicit, 0);
      assert_eq!(s.conditional, 0.0);
    }
    Ok(())
  }

  #[rstest]
  fn test_local_disagreement_across_empty_clade(#[values("NNNN", "----")] missing: &'static str) -> Result<(), Report> {
    let case = ["GNNN", "ACGT", missing, missing, missing, "ACGT", "ACGT"];
    let tree = Tree::new(TREE, case)?;
    let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let mut screen = Screen::new(&tree.graph, &lengths, parts.iter().map(|p| (&p.partition, &p.gtr)))?;
    let edge = |name: &str| {
      let leaf = tree.graph.get_leaves().find(|n| &tree.names[n.key()] == name).unwrap();
      tree.graph.node_parent(leaf.key()).unwrap().unwrap().1
    };
    let scores = compare_local(&mut screen, &parts, &tree.graph, &lengths, edge("A"))?;
    let target = |name: &str| scores.iter().find(|(r, _)| r.edge == edge(name)).unwrap();
    let (near, a) = target("C");
    let (far, b) = target("E");
    assert_eq!((a.fixed, a.explicit, b.fixed, b.explicit), (0, 1, 0, 1));
    assert!(b.empty_edges > a.empty_edges);
    assert!(b.conditional > a.conditional);
    for (regraft, score) in [target("C"), target("E")] {
      let other = Tree::new(&regrafted_newick(&tree, &lengths, edge("A"), regraft)?, case)?;
      let (expected, _) = Split::Whole.reconstruct(&other, &other.branch_lengths)?;
      pretty_assert_abs_diff_eq!(
        score.conditional - scores[0].1.conditional,
        expected - scores[0].0.log_lh,
        epsilon = 1e-5
      );
    }
    pretty_assert_abs_diff_eq!(b.conditional - a.conditional, far.log_lh - near.log_lh, epsilon = 1e-5);
    Ok(())
  }

  #[test]
  fn test_local_order_and_partition_invariance() -> Result<(), Report> {
    let tree = Tree::new(POLYTOMIES, SUBTREE_N_RUN)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let (_, whole) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let (_, split) = Split::CodonPositionsOneModel.reconstruct(&tree, &tree.branch_lengths)?;
    let mut one = Screen::new(&tree.graph, &lengths, whole.iter().map(|p| (&p.partition, &p.gtr)))?;
    let mut many = Screen::new(&tree.graph, &lengths, split.iter().map(|p| (&p.partition, &p.gtr)))?;
    for edge in tree.graph.get_edges().map(|e| e.key()) {
      let scores = compare_local(&mut one, &whole, &tree.graph, &lengths, edge)?;
      let targets = scores.iter().skip(1).rev().map(|(r, _)| r.edge).collect_vec();
      let reversed = many.scores(edge, &targets)?;
      for ((_, a), b) in scores.iter().skip(1).zip(reversed.iter().skip(1).rev()) {
        pretty_assert_abs_diff_eq!(
          a.conditional - scores[0].1.conditional,
          b.conditional - reversed[0].conditional,
          epsilon = 1e-9
        );
      }
    }
    Ok(())
  }

  #[test]
  fn test_local_screen_short_branches_and_shared_missing_runs() -> Result<(), Report> {
    // The reference and the screen visit the same radius-two candidates.
    // Vary both the number and position of supported descendants.
    let mut nodes = vec![];
    let mut fasta = String::new();
    for tip in 0..32 {
      nodes.push(format!("L{tip}:0.0005"));
      let mut row = b"ACGT".repeat(1024);
      for (level, width) in [1, 2, 4, 8, 16].into_iter().enumerate() {
        let clade = tip / width;
        for j in 0..2 {
          let pos = (157 * clade + 863 * level + 991 * j) % row.len();
          row[pos] = b"TGCA"[pos % 4];
        }
      }
      // One shared clade gap, one local missing run and a repeated hit.
      let gap = (tip / 4) * 421;
      row[gap..gap + 512].fill(b'-');
      let start = (tip * 571) % 3800;
      row[start..start + 200].fill(b'N');
      if tip % 5 == 0 {
        row[1531] = b'G';
      }
      fasta.push_str(&format!(">L{tip}\n{}\n", String::from_utf8(row)?));
    }
    while nodes.len() > 2 {
      nodes = nodes
        .chunks_exact(2)
        .map(|pair| format!("({},{}):0.0005", pair[0], pair[1]))
        .collect();
    }
    let input = format!("({},{});", nodes[0], nodes[1]);
    let NwkParse {
      graph,
      names,
      branch_lengths,
      ..
    } = nwk_read(input.as_bytes())?;
    let aln = fasta_read(fasta.as_bytes(), &*NUC_ALPHABET)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect_vec();
    let (_, part) = run_sparse_marginal(&graph, &branch_lengths, &names, &aln, make_nonuniform_gtr()?)?;
    let lengths = branch_lengths_or_zero(&branch_lengths);
    let mut screen = Screen::new(&graph, &lengths, [(&part.partition, &part.gtr)])?;
    let params = RegraftSettings { max_radius: 2, ..FULL };
    let mut errors = vec![];
    let mut searches = 0;
    let mut hits = 0;
    let mut shortlist = 0;
    let mut regret = 0.0_f64;
    for edge in graph.get_edges().map(|e| e.key()) {
      if !prunable(&graph, edge)? {
        continue;
      }
      let reference = regraft_scores(std::slice::from_ref(&part), &graph, &lengths, edge, params)?.regrafts;
      let targets = reference.iter().skip(1).map(|r| r.edge).collect_vec();
      let scores = screen.scores(edge, &targets)?;
      let mut order = (1..scores.len()).collect_vec();
      order.sort_by(|&a, &b| scores[b].conditional.total_cmp(&scores[a].conditional));
      let best = order
        .iter()
        .map(|&i| reference[i].log_lh)
        .fold(f64::NEG_INFINITY, f64::max);
      let loss = best - reference[order[0]].log_lh;
      regret = regret.max(loss);
      hits += usize::from(loss < 1e-5);
      shortlist += usize::from(order.iter().take(3).any(|&i| best - reference[i].log_lh < 1e-5));
      searches += 1;
      for i in order {
        errors
          .push(((scores[i].conditional - scores[0].conditional) - (reference[i].log_lh - reference[0].log_lh)).abs());
      }
    }
    errors.sort_by(f64::total_cmp);
    eprintln!(
      "Shared runs: {} alternatives, {hits}/{searches} first, {shortlist}/{searches} top three, maximum loss {regret}, median error {}, max error {}",
      errors.len(),
      errors[errors.len() / 2],
      errors.last().unwrap()
    );
    assert_eq!(searches, 60);
    assert_eq!(errors.len(), 444);
    assert_eq!(shortlist, searches);
    assert!(regret < 0.001);
    assert!(errors[errors.len() / 2] < 0.001);
    assert!(errors.iter().all(|e| e.is_finite()));
    Ok(())
  }

  #[test]
  fn test_local_screen_comparison() -> Result<(), Report> {
    let short = "(((A:0.001,B:0.002)AB:0.001,(C:0.0015,(D:0.001,E:0.002)DE:0.0005)CDE:0.001)X:0.0005,(F:0.003,G:0.001)FG:0.002)root;";
    for (label, newick, case) in [
      ("complete", TREE, CLEAN),
      ("missing", TREE, SUBTREE_N_RUN),
      ("clade", TREE, CLADE_N_RUN),
      ("short", short, CLADE_N_RUN),
      ("polytomy", POLYTOMIES, TARGET_WITHOUT_DATA),
    ] {
      let tree = Tree::new(newick, case)?;
      let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
      let lengths = branch_lengths_or_zero(&tree.branch_lengths);
      let mut screen = Screen::new(&tree.graph, &lengths, parts.iter().map(|p| (&p.partition, &p.gtr)))?;
      let mut max_error = 0.0_f64;
      let mut total = 0;
      let mut hits = 0;
      let mut alternatives = 0;
      let mut searches = 0;
      let mut fixed = 0;
      for edge in tree.graph.get_edges().map(|edge| edge.key()) {
        if !prunable(&tree.graph, edge)? {
          continue;
        }
        let scores = compare_local(&mut screen, &parts, &tree.graph, &lengths, edge)?;
        let (home, start) = &scores[0];
        let truth = scores.iter().max_by(|a, b| a.0.log_lh.total_cmp(&b.0.log_lh)).unwrap();
        let best = scores
          .iter()
          .max_by(|a, b| a.1.conditional.total_cmp(&b.1.conditional))
          .unwrap();
        hits += usize::from(truth.0.log_lh - best.0.log_lh < 1e-5);
        // Count alternatives separately so an easy stay cannot hide a bad ranking.
        let targets = &scores[1..];
        let best_target = targets
          .iter()
          .max_by(|a, b| a.1.conditional.total_cmp(&b.1.conditional))
          .unwrap();
        alternatives += usize::from(targets.iter().all(|r| r.0.log_lh - best_target.0.log_lh < 1e-5));
        searches += 1;
        for (r, s) in &scores {
          let error = (r.log_lh - home.log_lh) - (s.conditional - start.conditional);
          assert!(error.is_finite());
          assert_eq!(s.fixed + s.explicit, start.fixed + start.explicit);
          max_error = max_error.max(error.abs());
          total += 1;
          fixed += s.fixed;
        }
      }
      assert!(fixed > 0);
      assert_eq!(hits, searches);
      assert_eq!(alternatives, searches);
      if label == "complete" {
        assert!(max_error < 1e-8);
      }
      if label == "short" {
        assert!(max_error < 1e-5);
      }
      eprintln!(
        "{label}: {total} placements, {fixed} fixed columns, {hits}/{searches} winners, {alternatives}/{searches} alternatives, max gain error {max_error}"
      );
    }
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
        min_gain: 0.001,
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
      let summary = walker.scores(edge, params)?;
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
      min_gain: 0.001,
      max_radius: 6,
      drop: 10.0,
      optimize: 3,
      slack: Some(2),
    };
    let proposed = propose_moves(&parts, &tree.graph, &lengths, params)?;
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
          min_gain: 0.001,
          max_radius: 6,
          drop: 10.0,
          optimize,
          slack: Some(2),
        };
        let start = Instant::now();
        let mut count = 0;
        for _ in 0..50 {
          let proposed = propose_moves(&parts, &tree.graph, &lengths, params)?;
          count += proposed.places;
          std::hint::black_box(proposed);
        }
        let elapsed = start.elapsed();
        let proposed = propose_moves(&parts, &tree.graph, &lengths, params)?;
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
      min_gain: 0.001,
      max_radius: usize::MAX,
      drop: f64::INFINITY,
      optimize: 0,
      slack: None,
    };
    let epsilon = 1e-9 + split.accuracy(case)? + split.accuracy(missing)?;
    for edge in gaps.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&gaps.graph, edge)? {
        continue;
      }
      let a = regraft_scores(&g, &gaps.graph, &lengths, edge, params)?;
      let b = regraft_scores(&n, &unknown.graph, &lengths, edge, params)?;
      assert_eq!(a.regrafts.len(), b.regrafts.len());
      for (x, y) in izip!(a.regrafts, b.regrafts) {
        assert_eq!((x.edge, x.radius), (y.edge, y.radius));
        pretty_assert_abs_diff_eq!(x.log_lh, y.log_lh, epsilon = epsilon);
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
        min_gain: 0.001,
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
      let proposed = propose_moves(&parts, &tree.graph, &lengths, params)?;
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
    let accuracy = 3.0 * split.accuracy(case)?;

    let mut reattached = 0;
    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      if !prunable(&tree.graph, edge)? {
        continue;
      }
      let params = RegraftSettings { max_radius: 0, ..FULL };
      let regrafts = regraft_scores(&parts, &tree.graph, &lengths, edge, params)?.regrafts;
      assert_eq!(1, regrafts.len());
      let actual = regrafts[0].log_lh;
      pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-9 + accuracy);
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
    let accuracy = split.accuracy(case)?;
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
        let epsilon = 1e-9 + (regraft.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected, regraft.log_lh, epsilon = epsilon);
        regrafted += 1;
      }
    }
    assert_eq!(regrafted, n_regrafts);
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
    let accuracy = split.accuracy(case)?;
    let params = RegraftSettings { optimize: 3, ..FULL };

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
        let epsilon = 1e-9 + (regraft.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected, regraft.log_lh, epsilon = epsilon);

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
    let accuracy = split.accuracy(case)?;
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
        regraft_in_partitions(&mut graph, &mut local, &mut moved, pruned, &regraft)?;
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
        pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-9 + 2.0 * accuracy);
        applied += 1;
      }
    }
    assert_eq!(n_regrafts, applied);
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
    let accuracy = Split::Whole.accuracy(case)? + Split::CodonPositionsOneModel.accuracy(case)?;
    pretty_assert_abs_diff_eq!(whole_log_lh, split_log_lh, epsilon = 1e-9 + accuracy);
    let params = RegraftSettings { optimize: 3, ..FULL };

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
        let epsilon = 1e-9 + (expected.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected.log_lh, actual.log_lh, epsilon = epsilon);
        compared += 1;
      }
      assert_eq!(expected.optimized.len(), actual.optimized.len());
      for (expected, actual) in izip!(&expected.optimized, &actual.optimized) {
        assert_eq!(expected.edge, actual.edge);
        let epsilon = 1e-9 + (expected.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected.log_lh, actual.log_lh, epsilon = epsilon);
      }
    }
    assert_eq!(compared, n_compared);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_parsimony_filter_scores_the_places_within_the_slack_of_the_best(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, CLADE_N_RUN, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, REAPPEARING, ROOT_GAP, AMBIGUOUS)] case: Case,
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
      let all = regraft_scores(&parts, &tree.graph, &lengths, pruned, full)?.regrafts;
      let costs = all
        .iter()
        .filter(|regraft| regraft.radius > 0)
        .map(|regraft| {
          let (above, below) = tree.graph.edge_endpoints(regraft.edge)?;
          let endpoints = match schedule.children(above) {
            &[(left, _), (right, _)] if schedule.parents(above).is_empty() => (left, right),
            _ => (above, below),
          };
          Ok((regraft, cost(endpoints.0, Some(endpoints.1))))
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let best = costs.iter().map(|&(_, cost)| cost).fold(cost(parent, None), usize::min);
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
    let accuracy = sparse_log_lh_accuracy(tree.aln.iter().map(|record| &record.seq), &NUC_ALPHABET);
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
      pretty_assert_abs_diff_eq!(expected_longer - expected_at_start, actual, epsilon = 1e-9 + 2.0 * accuracy);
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
      let mut total = 0.0;
      let mut parts = vec![];
      for (sites, gtr) in self.parts()? {
        let aln = tree.aln.iter().map(|record| columns(record, sites)).collect_vec();
        let (log_lh, part) = run_sparse_marginal(&tree.graph, branch_lengths, &tree.names, &aln, gtr)?;
        total += log_lh;
        parts.push(part);
      }
      Ok((total, parts))
    }

    fn accuracy(self, case: [&str; 7]) -> Result<f64, Report> {
      let records = Tree::new(TREE, case)?.aln;
      Ok(
        self
          .parts()?
          .into_iter()
          .map(|(sites, _)| {
            let aln = records.iter().map(|record| columns(record, sites)).collect_vec();
            sparse_log_lh_accuracy(aln.iter().map(|record| &record.seq), &NUC_ALPHABET)
          })
          .sum(),
      )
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
