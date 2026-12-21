#[cfg(test)]
mod tests {
  use super::super::{
    CLADE_N_RUN, CLEAN, FULL, POLYTOMIES, SUBTREE_N_RUN, Split, TARGET_WITHOUT_DATA, TREE, Tree, regrafted_newick,
  };
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::params::RegraftSettings;
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::walk::local::{Score, Screen};
  use crate::partition::marginal::sparse::walk::{Regraft, prunable, regraft_scores};
  use crate::test_utils::{NUC_ALPHABET, leaf_seq_inputs, make_nonuniform_gtr, run_sparse_marginal};
  use eyre::Report;
  use itertools::Itertools;
  use rstest::rstest;
  use std::fmt::Write;
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::pretty_assert_abs_diff_eq;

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
      assert_eq!(1, s.fixed + s.explicit);
      pretty_assert_abs_diff_eq!(s.conditional, model.pi()[2].ln(), epsilon = 1e-10);
    }
    for s in screen.scores(edge("B"), &targets)? {
      assert_eq!(0, s.fixed + s.explicit);
      assert_eq!(0.0, s.conditional);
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
    assert_eq!((0, 1, 0, 1), (a.fixed, a.explicit, b.fixed, b.explicit));
    assert!(b.empty_edges > a.empty_edges);
    assert!(b.conditional > a.conditional);
    for (regraft, score) in [target("C"), target("E")] {
      let other = Tree::new(&regrafted_newick(&tree, &lengths, edge("A"), regraft)?, case)?;
      let (expected, _) = Split::Whole.reconstruct(&other, &other.branch_lengths)?;
      pretty_assert_abs_diff_eq!(
        score.conditional - scores[0].1.conditional,
        expected - scores[0].0.log_lh,
        epsilon = 1e-9
      );
    }
    pretty_assert_abs_diff_eq!(b.conditional - a.conditional, far.log_lh - near.log_lh, epsilon = 1e-9);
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
    let mut nodes = vec![];
    let mut fasta = String::new();
    for tip in 0_usize..32 {
      nodes.push(format!("L{tip}:0.0005"));
      let mut row = b"ACGT".repeat(1024);
      for (level, width) in [1, 2, 4, 8, 16].into_iter().enumerate() {
        let clade = tip.div_euclid(width);
        for j in 0..2 {
          let pos = (157 * clade + 863 * level + 991 * j) % row.len();
          row[pos] = b"TGCA"[pos % 4];
        }
      }

      let gap = tip.div_euclid(4) * 421;
      row[gap..gap + 512].fill(b'-');
      let start = (tip * 571) % 3800;
      row[start..start + 200].fill(b'N');
      if tip % 5 == 0 {
        row[1531] = b'G';
      }
      writeln!(fasta, ">L{tip}\n{}", String::from_utf8(row)?)?;
    }
    while nodes.len() > 2 {
      nodes = nodes
        .as_chunks::<2>()
        .0
        .iter()
        .map(|[a, b]| format!("({a},{b}):0.0005"))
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
      hits += usize::from(loss < 1e-7);
      shortlist += usize::from(order.iter().take(3).any(|&i| best - reference[i].log_lh < 1e-7));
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
      errors[errors.len().div_euclid(2)],
      errors.last().unwrap()
    );
    assert_eq!(60, searches);
    assert_eq!(444, errors.len());
    assert_eq!(shortlist, searches);
    eprintln!("SCREEN_QUALITY shared {regret} {}", errors[errors.len().div_euclid(2)]);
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
        hits += usize::from(truth.0.log_lh - best.0.log_lh < 1e-7);

        let targets = &scores[1..];
        let best_target = targets
          .iter()
          .max_by(|a, b| a.1.conditional.total_cmp(&b.1.conditional))
          .unwrap();
        alternatives += usize::from(targets.iter().all(|r| r.0.log_lh - best_target.0.log_lh < 1e-7));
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
        eprintln!("SCREEN_QUALITY short {max_error}");
      }
      eprintln!(
        "{label}: {total} placements, {fixed} fixed columns, {hits}/{searches} winners, {alternatives}/{searches} alternatives, max gain error {max_error}"
      );
    }
    Ok(())
  }
}
