#[cfg(test)]
mod tests {
  use crate::cancel::{Cancel, CancelledError, NoopCancel};
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::gtr::GTR;
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::alignment_indels::{assembled_edge_indels, sparse_alignment_groups};
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::marginal::sparse::path_states::PathStates;
  use crate::partition::marginal::sparse::placement::{
    FitSettings, Lengths, PartitionMessages, Placement, Placements, SearchCache, SiblingEquivalence, Walk,
    audit_zero_arms, rescoring_fitted, take_explicit_away, take_interned_away, take_saturated_away, without_clipping,
    without_interning,
  };
  use crate::partition::marginal::sparse::regraft::{Move, MoveBatch};
  use crate::partition::marginal::sparse::rounds::{Candidate, Refined, RoundSettings, candidates, select};
  use crate::partition::marginal::sparse::sequences::fitch_sequence;
  use crate::partition::marginal::sparse::vertex::take_saturated_sites;
  use crate::partition::resolve::{PartitionLayout, PartitionOrigin};
  use crate::seq::composition::Composition;
  use crate::test_utils::{
    make_nonuniform_gtr, nuc_records, run_dense_marginal, run_dense_marginal_with_total_length,
    run_sparse_marginal_with_fold, run_sparse_marginal_with_total_length,
  };
  use eyre::Report;
  use itertools::{Itertools, izip};
  use rand::RngExt;
  use rstest::rstest;
  use std::collections::{BTreeMap, BTreeSet};
  use std::fmt::Write as _;
  use std::sync::atomic::{AtomicUsize, Ordering};
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node_names::NodeNames;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::pretty_assert_map_abs_diff_eq;
  use treetime_utils::sync::random::get_random_number_generator;

  const N_SEEDS: u64 = 64;
  const N_SITES: usize = 24;

  /// For every subtree of random small trees, the walk reaches every edge outside the subtree, and every place it
  /// scores gives the log-likelihood, and the gain over the tree, that dense inference gives the rebuilt tree. Dense
  /// inference shares no likelihood code with sparse. The trees carry deletions above whole neighbourhoods, nested
  /// deletions and insertions, `N` runs over whole clades, and ambiguity codes.
  #[test]
  fn test_every_place_the_walk_scores_gives_the_dense_log_lh_of_the_rebuilt_tree() -> Result<(), Report> {
    for seed in 0..N_SEEDS {
      let case = Case::random(seed)?;
      let checked = walk_and_dense(&case.tree.newick(), &case.fasta(), &case.gtr()?)?;
      assert_eq!(
        checked.expected_targets, checked.actual_targets,
        "seed {seed}: the places the walk reaches"
      );
      assert!(checked.actual.len() > 1, "seed {seed}: the walk scored no place");
      pretty_assert_map_abs_diff_eq!(checked.expected, checked.actual, epsilon = 1e-9);
      pretty_assert_map_abs_diff_eq!(checked.expected_gains, checked.actual_gains, epsilon = 1e-9);
    }
    Ok(())
  }

  /// Every place of the walk fitted, and the fitted stay, give the dense log-likelihood of the tree at their lengths,
  /// at least the score at their starting lengths, and no higher dense log-likelihood when one of their fitted lengths
  /// moves by a small fraction, or up by a small step from zero: each fitted length is a maximum. For the stay, the
  /// lengths are those of its free arms, where an arm across a binary root spans both edges of the root.
  #[test]
  fn test_fitted_places_and_stays_give_the_dense_log_lh_at_their_lengths() -> Result<(), Report> {
    let mut worst_perturbed = (f64::NEG_INFINITY, String::new());
    for seed in 0..N_FITTED_SEEDS {
      let case = Case::random(seed)?;
      let newick = case.tree.newick();
      let fasta = case.fasta();
      let gtr = case.gtr()?;
      let NwkParse {
        graph,
        branch_lengths,
        names,
        ..
      } = nwk_read(newick.as_bytes())?;
      let tree = Tree::from_graph(&graph, &names, &branch_lengths)?;
      let records = nuc_records(&fasta)?;
      let (_, recon) = run_sparse_marginal_with_fold(
        &graph,
        &branch_lengths,
        &names,
        &records,
        gtr.clone(),
        FoldTolerance::EXACT,
      )?;
      let lengths: EdgeMap<f64> = branch_lengths
        .iter()
        .map(|(key, length)| (key, length.unwrap_or(0.0)))
        .collect();
      let schedule = GraphSchedule::new(&graph)?;
      let states = PathStates::new(&recon.partition, &schedule)?;
      let mut expected = Scores::new();
      let mut actual = Scores::new();
      for edge in graph.get_edges() {
        let (_, subtree) = graph.edge_endpoints(edge.key())?;
        let walk = Walk {
          graph: &graph,
          partition: &recon.partition,
          states: &states,
          gtr: &recon.gtr,
          lengths: &lengths,
          backward: &recon.edges.backward,
          forward: &recon.edges.forward,
          pruned: edge.key(),
        };
        let pruned = tree.index(&names[subtree])?;
        let starts = walk
          .scores(usize::MAX)?
          .into_iter()
          .map(|place| (place.target, place.log_lh.value()))
          .collect::<BTreeMap<_, _>>();
        for place in walk.fitted(usize::MAX, usize::MAX, usize::MAX)? {
          let (_, target_child) = graph.edge_endpoints(place.target)?;
          let target = tree.index(&names[target_child])?;
          let key = format!("seed {seed}: {} -> {}", &names[subtree], &names[target_child]);
          let at = |above: f64, below: f64, pendant: f64| tree.moved_at(pruned, target, above, below, pendant).newick();
          let Lengths { above, below, pendant } = place.lengths;
          expected.insert(key.clone(), dense_of(&at(above, below, pendant), &fasta, &gtr)?);
          actual.insert(key.clone(), place.log_lh.value());
          expected.insert(format!("{key} no worse than its start"), 0.0);
          actual.insert(
            format!("{key} no worse than its start"),
            (starts[&place.target] - place.log_lh.value()).max(0.0),
          );
          for (arm, length) in [("above", above), ("below", below), ("pendant", pendant)] {
            for moved in perturbed(length) {
              let newick = match arm {
                "above" => at(moved, below, pendant),
                "below" => at(above, moved, pendant),
                _ => at(above, below, moved),
              };
              let excess = dense_of(&newick, &fasta, &gtr)? - place.log_lh.value();
              if excess > worst_perturbed.0 {
                worst_perturbed = (excess, format!("{key}, {arm} {length} to {moved}"));
              }
            }
          }
        }
        let stay = walk.fitted_stay()?;
        // The tree with the arms of the stay at the given lengths.
        let stayed_at = |arm_lengths: &[f64]| -> Result<String, Report> {
          let mut stayed = tree.clone();
          for (arm, &length) in stay.arms.iter().zip(arm_lengths) {
            for (edge, length) in arm.edge_lengths(length, &lengths, walk.shortest_length()) {
              let (_, child) = graph.edge_endpoints(edge)?;
              let node = stayed.index(&names[child])?;
              stayed.nodes[node].length = length;
            }
          }
          Ok(stayed.newick())
        };
        let fitted_lengths = stay.arms.iter().map(|arm| arm.length).collect::<Vec<_>>();
        let key = format!("seed {seed}: stay of {}", &names[subtree]);
        expected.insert(key.clone(), dense_of(&stayed_at(&fitted_lengths)?, &fasta, &gtr)?);
        actual.insert(key.clone(), stay.log_lh.value());
        for (index, arm) in stay.arms.iter().enumerate().filter(|(_, arm)| arm.free) {
          for moved in perturbed(arm.length) {
            let mut arm_lengths = fitted_lengths.clone();
            arm_lengths[index] = moved;
            let excess = dense_of(&stayed_at(&arm_lengths)?, &fasta, &gtr)? - stay.log_lh.value();
            if excess > worst_perturbed.0 {
              worst_perturbed = (excess, format!("{key}, arm {index} {} to {moved}", arm.length));
            }
          }
        }
        expected.insert(format!("{key} no worse than the tree"), 0.0);
        actual.insert(
          format!("{key} no worse than the tree"),
          (walk.stay()?.value() - stay.log_lh.value()).max(0.0),
        );
      }
      pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    }
    assert!(
      worst_perturbed.0 <= PERTURBED_TOLERANCE,
      "a perturbed length scores higher by {}: {}",
      worst_perturbed.0,
      worst_perturbed.1
    );
    Ok(())
  }

  /// At a polytomy of many divergent children, the fitted stay gives the dense log-likelihood at its lengths, is no
  /// worse than the tree, and its pendant is a maximum: the fit takes the children it does not change as one product,
  /// so no product of their many rows underflows, which would leave the pendant at its start.
  #[test]
  fn test_the_fitted_stay_at_a_large_polytomy_gives_the_dense_log_lh() -> Result<(), Report> {
    let mut rng = get_random_number_generator(7);
    let root: Vec<u8> = std::iter::repeat_with(|| BASES[rng.random_range(0..4)])
      .take(N_SITES)
      .collect();
    let mut leaves = vec![];
    let mut fasta = String::new();
    for index in 0..N_STAR_LEAVES {
      let seq = root
        .iter()
        .map(|&base| {
          if rng.random_range(0.0..1.0) < 0.3 {
            BASES[rng.random_range(0..4)]
          } else {
            base
          }
        })
        .collect::<Vec<_>>();
      writeln!(fasta, ">L{index}\n{}", String::from_utf8(seq)?)?;
      leaves.push(format!("L{index}:0.0{}", 1 + index % 9));
    }
    let newick = format!("({})root;", leaves.join(","));
    let gtr = jc69(JC69Params::default())?;
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let tree = Tree::from_graph(&graph, &names, &branch_lengths)?;
    let records = nuc_records(&fasta)?;
    let (_, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr.clone(),
      FoldTolerance::EXACT,
    )?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    let pruned = graph.get_edges().next().ok_or_else(|| eyre::eyre!("no edge"))?.key();
    let walk = Walk {
      graph: &graph,
      partition: &recon.partition,
      states: &states,
      gtr: &recon.gtr,
      lengths: &lengths,
      backward: &recon.edges.backward,
      forward: &recon.edges.forward,
      pruned,
    };
    let stay = walk.fitted_stay()?;
    let stayed_at = |arm_lengths: &[f64]| -> Result<String, Report> {
      let mut stayed = tree.clone();
      for (arm, &length) in stay.arms.iter().zip(arm_lengths) {
        for (edge, length) in arm.edge_lengths(length, &lengths, walk.shortest_length()) {
          let (_, child) = graph.edge_endpoints(edge)?;
          let node = stayed.index(&names[child])?;
          stayed.nodes[node].length = length;
        }
      }
      Ok(stayed.newick())
    };
    let fitted_lengths = stay.arms.iter().map(|arm| arm.length).collect::<Vec<_>>();
    let mut excess = 0.0_f64;
    for (index, arm) in stay.arms.iter().enumerate().filter(|(_, arm)| arm.free) {
      for moved in perturbed(arm.length) {
        let mut arm_lengths = fitted_lengths.clone();
        arm_lengths[index] = moved;
        excess = excess.max(dense_of(&stayed_at(&arm_lengths)?, &fasta, &gtr)? - stay.log_lh.value());
      }
    }
    pretty_assert_map_abs_diff_eq!(
      BTreeMap::from([
        ("fitted stay", dense_of(&stayed_at(&fitted_lengths)?, &fasta, &gtr)?),
        ("no worse", 0.0),
        ("gain of a perturbed length", 0.0)
      ]),
      BTreeMap::from([
        ("fitted stay", stay.log_lh.value()),
        ("no worse", (walk.stay()?.value() - stay.log_lh.value()).max(0.0)),
        ("gain of a perturbed length", excess)
      ]),
      epsilon = 1e-8
    );
    Ok(())
  }

  #[test]
  fn test_folding_saturated_tables_of_a_wide_product_changes_no_score() -> Result<(), Report> {
    let n_leaves = 150;
    let n_sites = 200;
    let mut rng = get_random_number_generator(11);
    let root: Vec<u8> = std::iter::repeat_with(|| BASES[rng.random_range(0..4)])
      .take(n_sites)
      .collect();
    let mut fasta = String::new();
    let mut leaves = vec![];
    for index in 0..n_leaves {
      let mut seq = root
        .iter()
        .map(|&base| {
          if rng.random_bool(0.0005) {
            BASES[rng.random_range(0..4)]
          } else {
            base
          }
        })
        .collect::<Vec<_>>();
      if rng.random_bool(0.5) {
        let length = rng.random_range(5..40);
        let start = rng.random_range(0..n_sites - length);
        seq[start..start + length].fill(b'N');
      }
      writeln!(fasta, ">L{index}\n{}", String::from_utf8(seq)?)?;
      leaves.push(format!("L{index}:0.00{}", 1 + index % 9));
    }
    let newick = format!("({})root;", leaves.join(","));
    let gtr = jc69(JC69Params::default())?;
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let records = nuc_records(&fasta)?;
    let (_, recon) =
      run_sparse_marginal_with_fold(&graph, &branch_lengths, &names, &records, gtr, FoldTolerance::EXACT)?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    let pruned = graph.get_edges().next().ok_or_else(|| eyre::eyre!("no edge"))?.key();
    let walk = Walk {
      graph: &graph,
      partition: &recon.partition,
      states: &states,
      gtr: &recon.gtr,
      lengths: &lengths,
      backward: &recon.edges.backward,
      forward: &recon.edges.forward,
      pruned,
    };

    take_saturated_away();
    take_saturated_sites();
    take_explicit_away();
    let folded = walk.scores(usize::MAX)?;
    let clipped = take_saturated_sites();
    let explicit_away = take_explicit_away();
    take_saturated_away();
    let unclipped = without_clipping(|| walk.scores(usize::MAX))?;
    let saturated_away = take_saturated_away();
    let plain = without_interning(|| walk.scores(usize::MAX))?;
    let undivided = walk.scores_dividing_from(usize::MAX, usize::MAX)?;

    assert!(clipped > 0, "no site of the wide product was clipped");
    assert!(
      saturated_away > 0,
      "no table of the unclipped wide product was saturated"
    );
    assert!(explicit_away > 0, "no explicit row of the wide product was folded");
    for (folded, unclipped) in izip!(&folded, &unclipped) {
      assert_eq!((folded.target, folded.cost), (unclipped.target, unclipped.cost));
      assert!(
        (folded.log_lh.value() - unclipped.log_lh.value()).abs() < 1e-10,
        "clipped {} against unclipped {}",
        folded.log_lh.value(),
        unclipped.log_lh.value()
      );
    }
    assert_eq!(folded.len(), n_leaves - 1);
    for (folded, plain, undivided) in izip!(&folded, &plain, &undivided) {
      assert_eq!((folded.target, folded.cost), (plain.target, plain.cost));
      assert_eq!(folded.target, undivided.target);
      assert!(
        (folded.log_lh.value() - plain.log_lh.value()).abs() < 1e-10,
        "folded {} against plain division {}",
        folded.log_lh.value(),
        plain.log_lh.value()
      );
      assert!(
        (folded.log_lh.value() - undivided.log_lh.value()).abs() < 1e-8,
        "folded {} against no division {}",
        folded.log_lh.value(),
        undivided.log_lh.value()
      );
    }
    Ok(())
  }

  #[test]
  fn test_saturated_division_with_indels_and_mixed_rates() -> Result<(), Report> {
    let mut tree = Tree { nodes: vec![], root: 0 };
    let root = tree.add("root", None, 0.0);
    let mut seqs = BTreeMap::new();
    for index in 0..160 {
      let name = format!("L{index}");
      let leaf = tree.add(&name, Some(root), 0.001);
      tree.nodes[root].children.push(leaf);
      let mut seq = BASES.repeat(30);
      for offset in [0, 40, 80] {
        let start = offset + 2 + index % 24;
        seq[start..start + 3].fill(if index % 3 == 0 { b'N' } else { b'-' });
        if index == 1 {
          seq[offset + 32] = b'T';
        }
      }
      seq[38..43].fill(if index == 2 { b'C' } else { b'-' });
      seqs.insert(name, seq);
    }
    let case = Case {
      tree,
      seqs,
      nonuniform: true,
    };
    let run = Partitioned::new(&case, &[0, 40, 80, 120], &mixed_gtrs()?)?;
    let states = run.states()?;
    let messages = run.messages(&states);
    let pruned = run
      .graph
      .get_edges()
      .next()
      .ok_or_else(|| eyre::eyre!("no edge"))?
      .key();
    for part in &messages {
      assert!(part.partition.obs_edges().iter().any(|(_, obs)| !obs.indels.is_empty()));
      take_saturated_sites();
      run.placements(std::slice::from_ref(part), pruned)?.scores(1)?;
      assert!(take_saturated_sites() > 0, "no clipped site in partition");
      take_saturated_away();
      without_clipping(|| run.placements(std::slice::from_ref(part), pruned)?.scores(1))?;
      assert!(take_saturated_away() > 0, "no saturated table in unclipped partition");
    }
    let placements = run.placements(&messages, pruned)?;
    let folded = placements.scores(1)?;
    let plain = without_interning(|| placements.scores(1))?;
    let direct = placements.scores_dividing_from(1, usize::MAX)?;
    assert_eq!(folded.len(), 159);
    assert_eq!(plain.len(), folded.len());
    assert_eq!(direct.len(), folded.len());
    for (a, b, c) in izip!(folded, plain, direct) {
      assert_eq!((a.target, a.cost), (b.target, b.cost));
      assert_eq!((a.target, a.cost), (c.target, c.cost));
      assert!(
        (a.log_lh.value() - b.log_lh.value()).abs() < 1e-9,
        "target {}",
        a.target
      );
      assert!(
        (a.log_lh.value() - c.log_lh.value()).abs() < 1e-8,
        "target {}",
        a.target
      );
    }
    Ok(())
  }

  #[test]
  fn test_interning_the_full_product_changes_no_score() -> Result<(), Report> {
    let mut compared = 0;
    let mut interned_away = 0;
    for seed in 0..N_PARTITIONED_SEEDS {
      let case = Case::random(seed)?;
      let run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      let states = run.states()?;
      let messages = run.messages(&states);
      for edge in run.graph.get_edges() {
        let placements = run.placements(&messages, edge.key())?;
        take_interned_away();
        let interned = placements.scores(usize::MAX)?;
        interned_away += take_interned_away();
        let plain = without_interning(|| placements.scores(usize::MAX))?;
        assert_eq!(
          interned.iter().map(|place| (place.target, place.cost)).collect_vec(),
          plain.iter().map(|place| (place.target, place.cost)).collect_vec(),
          "seed {seed}"
        );
        for (a, b) in izip!(&interned, &plain) {
          assert!(
            (a.log_lh.value() - b.log_lh.value()).abs() < 1e-10,
            "seed {seed}, edge {}: interned {} against {}",
            edge.key(),
            a.log_lh.value(),
            b.log_lh.value()
          );
          compared += 1;
        }
      }
    }
    assert!(compared > 100, "{compared}");
    assert!(interned_away > 0, "no full product had a duplicate table");
    Ok(())
  }

  #[test]
  fn test_fitted_scores_from_rows_match_a_walk_at_the_fitted_lengths() -> Result<(), Report> {
    let settings = RoundSettings::search(usize::MAX, usize::MAX, 1e-6);
    let mut compared = 0;
    for seed in 0..N_PARTITIONED_SEEDS {
      let case = Case::random(seed)?;
      let run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      let states = run.states()?;
      let messages = run.messages(&states);
      for edge in run.graph.get_edges() {
        if !MoveBatch::prunable(&run.graph, edge.key())? {
          continue;
        }
        let placements = run.placements(&messages, edge.key())?;
        let fitted = |rescore: bool| {
          let fit = || placements.fitted_with(usize::MAX, usize::MAX, settings.shortlist, &settings.fit);
          if rescore { rescoring_fitted(fit) } else { fit() }
        };
        let (from_rows, walked) = (fitted(false)?, fitted(true)?);
        let summary = |places: &[Placement]| places.iter().map(|place| (place.target, place.cost)).collect_vec();
        assert_eq!(
          summary(&from_rows),
          summary(&walked),
          "seed {seed}, edge {}",
          edge.key()
        );
        for (rows, walk) in izip!(&from_rows, &walked) {
          assert_eq!(rows.lengths, walk.lengths, "seed {seed}");
          assert!(
            (rows.log_lh.value() - walk.log_lh.value()).abs() < 1e-8,
            "seed {seed}, edge {}: rows {} against the walk {}",
            edge.key(),
            rows.log_lh.value(),
            walk.log_lh.value()
          );
          compared += 1;
        }
      }
    }
    assert!(compared > 100, "{compared}");
    Ok(())
  }

  /// With the sites divided into partitions under different models, which share the branch lengths and take the
  /// total length of all, every place the walks score, every fitted place and the fitted stay give the dense
  /// log-likelihood summed over the partitions, and each fitted length is a maximum of that sum.
  #[test]
  fn test_partitions_give_the_summed_dense_log_lh() -> Result<(), Report> {
    let mut worst_perturbed = (f64::NEG_INFINITY, String::new());
    for seed in 0..N_PARTITIONED_SEEDS {
      let case = Case::random(seed)?;
      let run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      let Partitioned {
        graph,
        names,
        tree,
        lengths,
        ..
      } = &run;
      let states = run.states()?;
      let messages = run.messages(&states);
      let tree_log_lh = run.summed_dense(&run.newick)?;
      let mut expected = Scores::new();
      let mut actual = Scores::new();
      for edge in graph.get_edges() {
        let (_, subtree) = graph.edge_endpoints(edge.key())?;
        let placements = run.placements(&messages, edge.key())?;
        let pruned = tree.index(&names[subtree])?;
        let name = &names[subtree];
        expected.insert(format!("seed {seed}: stay of {name}"), tree_log_lh);
        actual.insert(format!("seed {seed}: stay of {name}"), placements.stay()?.value());
        let mut starts = BTreeMap::new();
        for place in placements.scores(usize::MAX)? {
          let (_, target_child) = graph.edge_endpoints(place.target)?;
          let target = tree.index(&names[target_child])?;
          let key = format!("seed {seed}: {name} -> {}", &names[target_child]);
          let Lengths { above, below, pendant } = place.lengths;
          expected.insert(
            key.clone(),
            run.summed_dense(&tree.moved_at(pruned, target, above, below, pendant).newick())?,
          );
          actual.insert(key.clone(), place.log_lh.value());
          expected.insert(format!("{key}: split"), tree.nodes[target].length);
          actual.insert(format!("{key}: split"), above + below);
          starts.insert(place.target, place.log_lh.value());
        }
        for place in placements.fitted(usize::MAX, usize::MAX, usize::MAX)? {
          let (_, target_child) = graph.edge_endpoints(place.target)?;
          let target = tree.index(&names[target_child])?;
          let key = format!("seed {seed}: {name} -> {} fitted", &names[target_child]);
          let at = |above: f64, below: f64, pendant: f64| tree.moved_at(pruned, target, above, below, pendant).newick();
          let Lengths { above, below, pendant } = place.lengths;
          expected.insert(key.clone(), run.summed_dense(&at(above, below, pendant))?);
          actual.insert(key.clone(), place.log_lh.value());
          expected.insert(format!("{key} no worse than its start"), 0.0);
          actual.insert(
            format!("{key} no worse than its start"),
            (starts[&place.target] - place.log_lh.value()).max(0.0),
          );
          for (arm, length) in [("above", above), ("below", below), ("pendant", pendant)] {
            for moved in perturbed(length) {
              let newick = match arm {
                "above" => at(moved, below, pendant),
                "below" => at(above, moved, pendant),
                _ => at(above, below, moved),
              };
              let excess = run.summed_dense(&newick)? - place.log_lh.value();
              if excess > worst_perturbed.0 {
                worst_perturbed = (excess, format!("{key}, {arm} {length} to {moved}"));
              }
            }
          }
        }
        let stay = placements.fitted_stay()?;
        let shortest = placements.shortest_length();
        let stayed_at = |arm_lengths: &[f64]| -> Result<String, Report> {
          let mut stayed = tree.clone();
          for (arm, &length) in stay.arms.iter().zip(arm_lengths) {
            for (edge, length) in arm.edge_lengths(length, lengths, shortest) {
              let (_, child) = graph.edge_endpoints(edge)?;
              let node = stayed.index(&names[child])?;
              stayed.nodes[node].length = length;
            }
          }
          Ok(stayed.newick())
        };
        let fitted_lengths = stay.arms.iter().map(|arm| arm.length).collect::<Vec<_>>();
        let key = format!("seed {seed}: fitted stay of {name}");
        expected.insert(key.clone(), run.summed_dense(&stayed_at(&fitted_lengths)?)?);
        actual.insert(key.clone(), stay.log_lh.value());
        expected.insert(format!("{key} no worse than the tree"), 0.0);
        actual.insert(
          format!("{key} no worse than the tree"),
          (tree_log_lh - stay.log_lh.value()).max(0.0),
        );
        for (index, arm) in stay.arms.iter().enumerate().filter(|(_, arm)| arm.free) {
          for moved in perturbed(arm.length) {
            let mut arm_lengths = fitted_lengths.clone();
            arm_lengths[index] = moved;
            let excess = run.summed_dense(&stayed_at(&arm_lengths)?)? - stay.log_lh.value();
            if excess > worst_perturbed.0 {
              worst_perturbed = (excess, format!("{key}, arm {index} {} to {moved}", arm.length));
            }
          }
        }
      }
      pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    }
    assert!(
      worst_perturbed.0 <= PERTURBED_TOLERANCE,
      "a perturbed length scores higher by {}: {}",
      worst_perturbed.0,
      worst_perturbed.1
    );
    Ok(())
  }

  /// Under one model, the sites divided into partitions give what the undivided sites give: the summed parsimony split
  /// and pendant, the summed log-likelihood at those lengths, and fits of the same log-likelihood.
  #[test]
  fn test_partitions_under_one_model_score_as_the_undivided_sites() -> Result<(), Report> {
    for seed in 0..N_PARTITIONED_SEEDS {
      let case = Case::random(seed)?;
      let gtr = case.gtr()?;
      let whole = Partitioned::new(&case, &[0, N_SITES], std::slice::from_ref(&gtr))?;
      let divided = Partitioned::new(&case, &cuts(seed), &[gtr.clone(), gtr.clone(), gtr])?;
      let (whole_states, states) = (whole.states()?, divided.states()?);
      let (whole_messages, messages) = (whole.messages(&whole_states), divided.messages(&states));
      let mut expected = Scores::new();
      let mut actual = Scores::new();
      for edge in whole.graph.get_edges() {
        let (_, subtree) = whole.graph.edge_endpoints(edge.key())?;
        let name = &whole.names[subtree];
        let undivided = whole.placements(&whole_messages, edge.key())?;
        let parts = divided.placements(&messages, edge.key())?;
        let key = format!("seed {seed}: {name}");
        whole.record(&mut expected, &key, &undivided)?;
        whole.record(&mut actual, &key, &parts)?;
      }
      pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-6);
    }
    Ok(())
  }

  /// The filter and the shortlist weigh the summed costs and scores: with slack zero or one, the places within it of
  /// the cheapest summed cost are scored, and a shortlist of one fits the place of the best summed starting score.
  #[test]
  fn test_partitions_filter_and_shortlist_by_the_summed_scores() -> Result<(), Report> {
    for seed in 0..N_PARTITIONED_SEEDS {
      let case = Case::random(seed)?;
      let run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      let states = run.states()?;
      let messages = run.messages(&states);
      for edge in run.graph.get_edges() {
        let (_, subtree) = run.graph.edge_endpoints(edge.key())?;
        let key = format!("seed {seed}: {}", &run.names[subtree]);
        let placements = run.placements(&messages, edge.key())?;
        let all = placements.scores(usize::MAX)?;
        let Some(best) = all.iter().map(|place| place.cost).min() else {
          continue;
        };
        for slack in [0, 1] {
          let expected = all
            .iter()
            .filter(|place| place.cost <= best + slack)
            .map(|place| place.target)
            .collect::<BTreeSet<_>>();
          let actual = placements
            .scores_within_slack(usize::MAX, slack)?
            .into_iter()
            .map(|place| place.target)
            .collect::<BTreeSet<_>>();
          assert_eq!(expected, actual, "{key}: the places within slack {slack}");
        }
        let best_start = all
          .iter()
          .max_by(|a, b| a.log_lh.value().total_cmp(&b.log_lh.value()))
          .map(|place| place.target);
        let shortlisted = placements
          .fitted(usize::MAX, usize::MAX, 1)?
          .into_iter()
          .map(|place| place.target)
          .collect::<Vec<_>>();
        assert_eq!(
          best_start.into_iter().collect::<Vec<_>>(),
          shortlisted,
          "{key}: the shortlist of one"
        );
      }
    }
    Ok(())
  }

  /// A place that no partition prefers alone is the cheapest by the summed cost, and with slack zero the only one the
  /// filter scores. On a star of background leaves, the subtree `S` shares all its changes of the first partition with
  /// `A` and one of the second; `B` three of the first and four of the second; `C` all of the second only:
  ///
  /// | place | first | second | summed |
  /// |-------|-------|--------|--------|
  /// | A     | 0     | 4      | 4      |
  /// | B     | 2     | 1      | 3      |
  /// | C     | 5     | 0      | 5      |
  #[test]
  fn test_the_filter_keeps_the_place_of_the_cheapest_summed_cost() -> Result<(), Report> {
    let leaves = ["S", "A", "B", "C", "D", "E", "F", "G", "H"];
    let newick = format!("({})root;", leaves.iter().map(|leaf| format!("{leaf}:0.1")).join(","));
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let seqs = BTreeMap::from(
      [
        ("S", "GGGGGAGGGGGA"),
        ("A", "GGGGGAGAAAAA"),
        ("B", "GGGAAAGGGGAA"),
        ("C", "AAAAAAGGGGGA"),
      ]
      .map(|(name, seq)| (name.to_owned(), seq.as_bytes().to_vec())),
    );
    let seqs = leaves
      .iter()
      .map(|&leaf| {
        let seq = seqs.get(leaf).cloned().unwrap_or_else(|| b"AAAAAAAAAAAA".to_vec());
        (leaf.to_owned(), seq)
      })
      .collect();
    let case = Case {
      tree: Tree::from_graph(&graph, &names, &branch_lengths)?,
      seqs,
      nonuniform: false,
    };
    let run = Partitioned::new(
      &case,
      &[0, 6, 12],
      &[make_nonuniform_gtr()?, jc69(JC69Params::default())?],
    )?;
    let states = run.states()?;
    let messages = run.messages(&states);
    let pruned = run
      .graph
      .get_edges()
      .map(|edge| edge.key())
      .find(|&edge| {
        run
          .graph
          .edge_endpoints(edge)
          .is_ok_and(|(_, child)| &run.names[child] == "S")
      })
      .ok_or_else(|| eyre::eyre!("no edge into S"))?;
    let named = |places: Vec<Placement>| -> Result<BTreeMap<String, usize>, Report> {
      places
        .into_iter()
        .map(|place| {
          let (_, child) = run.graph.edge_endpoints(place.target)?;
          Ok((run.names[child].to_owned(), place.cost))
        })
        .collect()
    };
    let costs = |parts: &[PartitionMessages<'_>]| -> Result<BTreeMap<String, usize>, Report> {
      named(run.placements(parts, pruned)?.scores(usize::MAX)?)
    };
    let mut actual = BTreeMap::new();
    for (index, part) in messages.iter().enumerate() {
      for (name, cost) in costs(std::slice::from_ref(part))? {
        actual.insert(format!("{name} partition {index}"), cost);
      }
    }
    for (name, cost) in costs(&messages)? {
      actual.insert(format!("{name} summed"), cost);
    }
    for (name, cost) in named(run.placements(&messages, pruned)?.scores_within_slack(usize::MAX, 0)?)? {
      actual.insert(format!("{name} within slack 0"), cost);
    }
    let mut expected = BTreeMap::new();
    for (name, first, second) in [("A", 0, 4), ("B", 2, 1), ("C", 5, 0)] {
      expected.insert(format!("{name} partition 0"), first);
      expected.insert(format!("{name} partition 1"), second);
      expected.insert(format!("{name} summed"), first + second);
    }
    for name in ["D", "E", "F", "G", "H"] {
      expected.insert(format!("{name} partition 0"), 5);
      expected.insert(format!("{name} partition 1"), 5);
      expected.insert(format!("{name} summed"), 10);
    }
    expected.insert("B within slack 0".to_owned(), 3);
    assert_eq!(expected, actual);
    Ok(())
  }

  /// The order of the partitions changes nothing: the places, their costs, starting lengths and scores, the fitted
  /// scores and the stays are the same with the partitions reversed and rotated.
  #[test]
  fn test_partitions_in_any_order_score_alike() -> Result<(), Report> {
    for seed in 0..N_PARTITIONED_SEEDS {
      let case = Case::random(seed)?;
      let run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      let states = run.states()?;
      let messages = run.messages(&states);
      let reversed = messages.iter().rev().copied().collect::<Vec<_>>();
      let rotated = messages
        .iter()
        .cycle()
        .skip(1)
        .take(messages.len())
        .copied()
        .collect::<Vec<_>>();
      let mut expected = Scores::new();
      let mut actual = Scores::new();
      for edge in run.graph.get_edges() {
        let (_, subtree) = run.graph.edge_endpoints(edge.key())?;
        let name = &run.names[subtree];
        for (order, permuted) in [("reversed", &reversed), ("rotated", &rotated)] {
          let key = format!("seed {seed}: {name} {order}");
          run.record(&mut expected, &key, &run.placements(&messages, edge.key())?)?;
          run.record(&mut actual, &key, &run.placements(permuted, edge.key())?)?;
        }
      }
      pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-6);
    }
    Ok(())
  }

  /// Partitions that take different total lengths would propagate a branch length differently, so they make no
  /// placement.
  #[test]
  fn test_partitions_of_different_total_lengths_make_no_placement() -> Result<(), Report> {
    let case = Case::random(0)?;
    let gtr = case.gtr()?;
    let whole = Partitioned::new(&case, &[0, N_SITES], std::slice::from_ref(&gtr))?;
    let half = Partitioned::new(&case, &[0, N_SITES - 4], &[gtr])?;
    let (whole_states, half_states) = (whole.states()?, half.states()?);
    let parts = [whole.messages(&whole_states)[0], half.messages(&half_states)[0]];
    let pruned = whole
      .graph
      .get_edges()
      .next()
      .map(|edge| edge.key())
      .ok_or_else(|| eyre::eyre!("no edge"))?;
    assert!(whole.placements(&parts, pruned).is_err());
    Ok(())
  }

  /// Every move the walk scores, at its starting and at its fitted lengths, applied to the tree and to the partitions in
  /// place, gives the summed log-likelihood the walk predicted, as do partitions rebuilt from the leaves on the moved
  /// tree: the move reuses the nodes and edges, and the events it rewrites describe the moved tree.
  #[test]
  fn test_applied_moves_give_their_predicted_log_lh() -> Result<(), Report> {
    check_applied_moves(0..N_APPLIED_SEEDS, |_, length| length)
  }

  /// A joined edge spans the lengths its two edges propagate at, each no shorter than the shortest length, as the
  /// scores of the moves take them.
  #[test]
  fn test_applied_moves_join_short_edges_at_their_propagated_lengths() -> Result<(), Report> {
    check_applied_moves(0..N_SHORTENED_SEEDS, |index, length| match index % 3 {
      0 => 0.0,
      1 => 1e-6,
      _ => length,
    })
  }

  const N_SHORTENED_SEEDS: u64 = 8;

  /// Rounds of moves, each searched on the partitions the round before rewrote in place: the best fitted place gives
  /// its predicted log-likelihood when applied alone, and with a second move in the same batch the partitions
  /// rewritten in place give the log-likelihood of partitions rebuilt from the leaves. Every round checks the
  /// rewritten partitions against the rebuilt ones.
  #[test]
  fn test_moves_in_rounds_and_batches_match_a_rebuild() -> Result<(), Report> {
    let mut expected = Scores::new();
    let mut actual = Scores::new();
    let mut batches = 0;
    for seed in 0..N_ROUND_SEEDS {
      let case = Case::random(seed)?;
      let mut run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      for round in 0..N_ROUNDS {
        let candidates = best_moves(&run)?;
        let Some(&(predicted, first)) = candidates.first() else {
          break;
        };
        let key = format!("seed {seed}, round {round}");
        let moved = run
          .moved(&[first])
          .map_err(|error| eyre::eyre!("{key}: {error}"))?
          .ok_or_else(|| eyre::eyre!("{key}: the best move does not apply"))?;
        check_vertex(&moved.graph, &moved.in_place, first).map_err(|error| eyre::eyre!("{key}: {error}"))?;
        expected.insert(format!("{key}: one move in place"), predicted);
        actual.insert(format!("{key}: one move in place"), moved.in_place_log_lh);
        expected.insert(format!("{key}: one move rebuilt"), predicted);
        actual.insert(format!("{key}: one move rebuilt"), moved.rebuilt_log_lh);
        for &(_, second) in &candidates[1..] {
          if let Some(both) = run
            .moved(&[first, second])
            .map_err(|error| eyre::eyre!("{key}, two moves: {error}"))?
          {
            expected.insert(format!("{key}: two moves"), both.rebuilt_log_lh);
            actual.insert(format!("{key}: two moves"), both.in_place_log_lh);
            batches += 1;
            break;
          }
        }
        run.advance(moved);
      }
    }
    assert!(batches > N_ROUND_SEEDS, "only {batches} batches of two moves applied");
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    Ok(())
  }

  const N_ROUND_SEEDS: u64 = 12;
  const N_ROUNDS: usize = 4;

  /// Rounds as a refinement runs them, on random trees: every move a round chooses applies after the moves before it,
  /// an accepted batch gains at least the best move less the tolerance and gives the log-likelihood of partitions
  /// rebuilt from the leaves on the moved tree, the chosen moves in the opposite order give the same log-likelihood,
  /// and a rejected round leaves the tree as it was.
  #[test]
  fn test_rounds_never_lose_and_match_a_rebuild() -> Result<(), Report> {
    let settings = RoundSettings {
      tolerance: 1e-9,
      ..RoundSettings::search(usize::MAX, usize::MAX, 1e-6)
    };
    let (mut batches, mut fallbacks, mut rejected) = (0, 0, 0);
    for seed in 0..N_REFINED_SEEDS {
      let case = Case::random(seed)?;
      let mut run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      let mut refined = Refined::new(run.graph.clone(), run.lengths.clone(), run.recons.clone(), &NoopCancel)?;
      for round_number in 0..N_ROUNDS {
        let key = format!("seed {seed}, round {round_number}");
        let before = refined.clone();
        let round = refined
          .round(&settings, &NoopCancel)
          .map_err(|error| eyre::eyre!("{key}: {error}"))?;
        let Some(best) = round.selection.chosen.first() else {
          break;
        };
        let Some(count) = round.accepted else {
          rejected += 1;
          assert_eq!(
            refined.log_lh.to_bits(),
            before.log_lh.to_bits(),
            "{key}: a rejected round changed the tree"
          );
          assert_eq!(
            edges_of(&refined),
            edges_of(&before),
            "{key}: a rejected round changed the tree"
          );
          break;
        };
        if round.attempts.len() > 1 {
          fallbacks += 1;
        }
        let gain = refined.log_lh - before.log_lh;
        assert!(
          gain >= best.gain - settings.tolerance,
          "{key}: gained {gain}, less than the best move's {}",
          best.gain
        );
        let chosen = &round.selection.chosen[..count];
        let last = round
          .attempts
          .last()
          .ok_or_else(|| eyre::eyre!("{key}: accepted without an attempt"))?;
        assert_eq!(last.moves, count, "{key}");
        assert!(
          (last.realised - gain).abs() < 1e-12,
          "{key}: realised {} against {gain}",
          last.realised
        );
        assert!(
          (last.predicted - chosen.iter().map(|candidate| candidate.gain).sum::<f64>()).abs() < 1e-12,
          "{key}"
        );
        assert!(round.candidates >= round.selection.chosen.len(), "{key}");
        let moves = chosen.iter().map(|candidate| candidate.mv).collect_vec();
        let moved = run
          .moved(&moves)
          .map_err(|error| eyre::eyre!("{key}: {error}"))?
          .ok_or_else(|| eyre::eyre!("{key}: the accepted batch does not apply"))?;
        for (label, log_lh) in [("in place", moved.in_place_log_lh), ("rebuilt", moved.rebuilt_log_lh)] {
          assert!(
            (log_lh - refined.log_lh).abs() < 1e-9,
            "{key}: {label} {log_lh} against the round's {}",
            refined.log_lh
          );
        }
        if count > 1 {
          batches += 1;
          let reversed = chosen.iter().rev().copied().collect_vec();
          let other_order = before
            .applied(&reversed, &NoopCancel)
            .map_err(|error| eyre::eyre!("{key}, reversed: {error}"))?;
          assert!(
            (other_order.log_lh - refined.log_lh).abs() < 1e-9,
            "{key}: reversed {} against {}",
            other_order.log_lh,
            refined.log_lh
          );
        }
        run.advance(moved);
      }
    }
    eprintln!("batches of several moves {batches}, fallbacks {fallbacks}, rejected rounds {rejected}");
    assert!(batches > 0, "no round accepted a batch of several moves");
    Ok(())
  }

  const N_REFINED_SEEDS: u64 = 24;

  struct CancelAfter {
    checks: AtomicUsize,
    limit: usize,
  }

  impl CancelAfter {
    fn new(limit: usize) -> Self {
      Self {
        checks: AtomicUsize::new(0),
        limit,
      }
    }

    fn checks(&self) -> usize {
      self.checks.load(Ordering::Relaxed)
    }
  }

  impl Cancel for CancelAfter {
    fn is_cancelled(&self) -> bool {
      self.checks.fetch_add(1, Ordering::Relaxed) >= self.limit
    }
  }

  fn refined_with_a_batch() -> Result<(Refined, RoundSettings), Report> {
    let settings = RoundSettings {
      tolerance: 1e-9,
      ..RoundSettings::search(usize::MAX, usize::MAX, 1e-6)
    };
    for seed in 0..N_REFINED_SEEDS {
      let case = Case::random(seed)?;
      let run = Partitioned::new(&case, &cuts(seed), &mixed_gtrs()?)?;
      let refined = Refined::new(run.graph.clone(), run.lengths.clone(), run.recons.clone(), &NoopCancel)?;
      if select(&refined.graph, &refined.candidates(&settings)?, settings.margin)?
        .chosen
        .len()
        > 1
      {
        return Ok((refined, settings));
      }
    }
    Err(eyre::eyre!("no seed gives a batch of several moves"))
  }

  #[test]
  fn test_rounds_stop_at_every_cancellation_and_leave_the_tree_as_it_was() -> Result<(), Report> {
    let (refined, settings) = refined_with_a_batch()?;
    let counting = CancelAfter::new(usize::MAX);
    let mut finished = refined.clone();
    finished.round(&settings, &counting)?;
    let total = counting.checks();
    let searched = refined.graph.get_edges().count();
    assert!(total > searched, "{total} checks for {searched} prunes");

    for limit in [0, searched.div_ceil(2), searched, total - 1] {
      let mut cancelled = refined.clone();
      let cancel = CancelAfter::new(limit);
      let error = cancelled
        .round(&settings, &cancel)
        .expect_err(&format!("a round cancelled after {limit} checks finished"));
      assert!(error.downcast_ref::<CancelledError>().is_some(), "{limit}: {error}");
      assert_eq!(cancel.checks(), limit + 1, "checks after the cancellation at {limit}");
      assert_eq!(cancelled.log_lh.to_bits(), refined.log_lh.to_bits(), "{limit}");
      assert_eq!(edges_of(&cancelled), edges_of(&refined), "{limit}");
    }
    Ok(())
  }

  #[test]
  fn test_search_reports_progress_before_every_prune_and_finds_the_same_candidates() -> Result<(), Report> {
    let (refined, settings) = refined_with_a_batch()?;
    let mut seen = vec![];
    let found = refined.search(&settings, &NoopCancel, &mut |at| seen.push(*at))?;

    let edges = refined.graph.get_edges().map(|edge| edge.key()).collect_vec();
    assert_eq!(seen.iter().map(|at| at.pruned).collect_vec(), edges);
    assert_eq!(
      seen.iter().map(|at| at.done).collect_vec(),
      (0..edges.len()).collect_vec()
    );
    assert!(seen.iter().all(|at| at.total == edges.len()));
    assert!(seen.iter().tuple_windows().all(|(a, b)| a.candidates <= b.candidates));
    assert!(seen.last().is_some_and(|at| at.candidates <= found.len()));
    let moves = |candidates: &[Candidate]| {
      candidates
        .iter()
        .map(|c| (c.mv.pruned, c.mv.target, c.gain.to_bits()))
        .collect_vec()
    };
    assert_eq!(moves(&found), moves(&refined.candidates(&settings)?));
    Ok(())
  }

  #[test]
  fn test_search_cache_and_sibling_equiv_match_uncached_selection() -> Result<(), Report> {
    // Tree with a 5-way polytomy containing three identical zero-length leaves (L1, L2, L3)
    // alongside two clades, plus a misplaced tip M that belongs in the distant clade.
    let newick = "((L1:0.0,L2:0.0,L3:0.0,(A:0.05,M:0.05):0.1):0.1,((B:0.05,C:0.05):0.1,D:0.05):0.1);";
    let fasta = "\
>L1\nAAAAAAAAAAAAAAAAAAAA\n\
>L2\nAAAAAAAAAAAAAAAAAAAA\n\
>L3\nAAAAAAAAAAAAAAAAAAAA\n\
>A\nAAACCCCAAAAAAAAAAAAA\n\
>M\nAAAAAAAAGGGGTTTTTTTT\n\
>B\nAAAAAAAAGGGGAAAAAAAA\n\
>C\nAAAAAAAAGGGGCCAAAAAA\n\
>D\nAAAAAAAAGGGGGGAAAAAA\n";
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let records = nuc_records(fasta)?;
    let gtr = jc69(JC69Params::default())?;
    let (_, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr,
      FoldTolerance::default(),
    )?;
    let refined = Refined::new(graph, lengths, vec![recon], &NoopCancel)?;
    let settings = RoundSettings::search(10, 0, 1e-4);

    // Directly verify that SiblingEquivalence deduplicates L2 and L3 while keeping L2 as backup when L1 is pruned.
    let edge_of = |tip: &str| -> Result<GraphEdgeKey, Report> {
      refined
        .graph
        .get_edges()
        .map(|edge| edge.key())
        .find(|&key| refined.graph.edge_endpoints(key).is_ok_and(|(_, child)| &names[child] == tip))
        .ok_or_else(|| eyre::eyre!("edge for {tip} not found"))
    };
    let (e_l1, e_l2, e_l3, e_a) = (edge_of("L1")?, edge_of("L2")?, edge_of("L3")?, edge_of("A")?);
    refined.with_messages(|parts| {
      let equiv = SiblingEquivalence::new(&refined.graph, &refined.lengths, parts);
      assert!(!equiv.skip_pruned(e_l1)?);
      assert!(equiv.skip_pruned(e_l2)?);
      assert!(equiv.skip_pruned(e_l3)?);
      assert!(!equiv.skip_target(e_l1, e_a)?);
      assert!(equiv.skip_target(e_l2, e_a)?);
      assert!(equiv.skip_target(e_l3, e_a)?);
      assert!(!equiv.skip_target(e_l2, e_l1)?, "L2 must stay as backup target when L1 is pruned");
      assert!(equiv.skip_target(e_l3, e_l1)?);
      Ok(())
    })?;

    let cached = refined.candidates(&settings)?;
    let cached_selected = select(&refined.graph, &cached, settings.margin)?;

    // Reference: uncached, non-deduplicated per-edge Placements::new.
    let mut uncached = vec![];
    refined.with_messages(|parts| {
      for edge in refined.graph.get_edges() {
        let pruned = edge.key();
        if !MoveBatch::prunable(&refined.graph, pruned)? {
          continue;
        }
        let placements = Placements::new(&refined.graph, &refined.lengths, pruned, parts)?;
        let fit = FitSettings {
          fit_above: refined.log_lh + settings.min_gain - settings.fit_margin,
          ..settings.fit
        };
        for place in placements.fitted_with(settings.radius, settings.slack, settings.shortlist, &fit)? {
          let gain = place.log_lh.value() - refined.log_lh;
          if gain > settings.min_gain {
            uncached.push(Candidate {
              mv: Move {
                pruned,
                target: place.target,
                lengths: place.lengths,
              },
              gain,
            });
          }
        }
      }
      Ok(())
    })?;
    uncached.sort_by(|a, b| {
      b.gain
        .total_cmp(&a.gain)
        .then_with(|| (a.mv.pruned, a.mv.target).cmp(&(b.mv.pruned, b.mv.target)))
    });
    let uncached_selected = select(&refined.graph, &uncached, settings.margin)?;

    assert!(!cached_selected.chosen.is_empty(), "expected at least one improving move");
    assert_eq!(cached_selected.chosen.len(), uncached_selected.chosen.len());
    for (a, b) in izip!(&cached_selected.chosen, &uncached_selected.chosen) {
      assert_eq!((a.mv.pruned, a.mv.target), (b.mv.pruned, b.mv.target));
      assert!(
        (a.gain - b.gain).abs() < 1e-9,
        "cached gain {} vs uncached gain {}",
        a.gain,
        b.gain
      );
    }
    Ok(())
  }

  #[test]
  fn test_local_first_fallback_finds_distant_move() -> Result<(), Report> {
    // Two well-separated clades (> 2 hops between tip X and misplaced tip M).
    // The left clade (X, Y, Z, W) is strongly supported by nested synapomorphies so no local move
    // near X gains likelihood; seeding `touched` at X must fall back to the rest of the tree to move M.
    let newick =
      "((((X:0.05,Y:0.05):0.2,Z:0.05):0.2,W:0.05):0.1,(((A:0.05,M:0.05):0.1,B:0.05):0.1,(C:0.05,D:0.05):0.1):0.1);";
    let fasta = "\
>X\nCCCCGGGGAAAAAAAAAATTA\n\
>Y\nCCCCGGGGAAAAAAAAAATTC\n\
>Z\nCCCCAAAAAAAAAAAAAATTG\n\
>W\nAAAAAAAAAAAAAAAAAATAA\n\
>A\nAAAAAAAACCCCAAAAAAAAA\n\
>B\nAAAAAAAACCAAAAAAAAAAA\n\
>C\nAAAAAAAAAAAAGGGGAAAAA\n\
>D\nAAAAAAAAAAAAGGGGTTAAA\n\
>M\nAAAAAAAAAAAAGGGGTTCCA\n";
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let records = nuc_records(fasta)?;
    let gtr = jc69(JC69Params::default())?;
    let (_, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr,
      FoldTolerance::default(),
    )?;
    let mut refined = Refined::new(graph, lengths, vec![recon], &NoopCancel)?;
    let settings = RoundSettings::search(3, 0, 1.0);

    let x_key = refined
      .graph
      .get_nodes()
      .map(|node| node.key())
      .find(|&key| &names[key] == "X")
      .ok_or_else(|| eyre::eyre!("node X not found"))?;
    let touched = BTreeSet::from([x_key]);
    let before = refined.log_lh;
    let (round, next_touched) = refined.round_near(&settings, Some(&touched), &NoopCancel)?;

    assert_eq!(
      round.searched_edges, round.total_edges,
      "fallback should search every remaining edge exactly once; accepted={:?}, chosen={:?}",
      round.accepted, round.selection.chosen
    );
    assert!(
      round.accepted.is_some_and(|n| n > 0),
      "fallback should find and accept the distant improving move"
    );
    assert!(refined.log_lh > before + 1.0, "expected likelihood gain");
    assert!(!next_touched.is_empty(), "accepted round should report touched nodes");
    Ok(())
  }

  #[test]
  fn test_sibling_classification_rejects_partial_inheritance_without_panicking() -> Result<(), Report> {
    use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
    use treetime_graph::scope::{EdgeScopes, Inheritance, SiteScope};

    let newick = "(L1:0.05,L2:0.05,C:0.05);";
    let fasta = ">L1\nACGTACGT\n>L2\nACGTACGT\n>C\nACGTACGT\n";
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let records = nuc_records(fasta)?;
    let gtr = jc69(JC69Params::default())?;
    let (_, mut recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr,
      FoldTolerance::default(),
    )?;

    // Build a partial inheritance that omits one of the two sibling leaf edges (and its backward entry).
    let mut scopes = EdgeScopes::new(1);
    let mut omitted = None;
    for edge in graph.get_edges() {
      let key = edge.key();
      let (_, child) = graph.edge_endpoints(key)?;
      if &names[child] == "L2" {
        omitted = Some(key);
        scopes.set(key, 0, SiteScope::Empty)?;
      } else {
        scopes.set(key, 0, SiteScope::Full)?;
      }
    }
    let omitted = omitted.ok_or_else(|| eyre::eyre!("edge for L2 not found"))?;
    recon.edges.backward.remove(omitted);
    let mut obs_edges = recon.partition.obs_edges().clone();
    obs_edges.remove(omitted);
    let partial_partition = PartitionMarginalSparse::new(
      recon.partition.alphabet.clone(),
      recon.partition.length,
      recon.partition.root_sequence().clone(),
      recon.partition.obs_nodes().clone(),
      obs_edges,
      Inheritance::segment(std::sync::Arc::new(scopes), 0)?,
    );

    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&partial_partition, &schedule)?;
    let parts = [PartitionMessages {
      partition: &partial_partition,
      states: &states,
      gtr: &recon.gtr,
      backward: &recon.edges.backward,
      forward: &recon.edges.forward,
    }];
    let settings = RoundSettings::search(10, 0, 1e-4);
    let err = candidates(&graph, &lengths, &parts, 0.0, &settings, &NoopCancel, &mut |_| {})
      .expect_err("partial-inheritance partition must return an error before sibling classification");
    assert!(
      err.to_string().contains("part of the graph"),
      "unexpected error message: {err}"
    );
    Ok(())
  }

  #[test]
  fn test_cached_hub_scores_match_dense_oracle_and_exercise_fallback() -> Result<(), Report> {
    // Compare per-placement scores with SearchCache enabled (and sibling filtering off) against uncached
    // direct placement scores across mixed-rate, indel-bearing, short-branch, and wide-polytomy trees,
    // verifying both hub reuse and spread-margin fallback paths.
    let gtrs = mixed_gtrs()?;
    let mut total_hub_hits = 0_usize;
    let mut total_fallbacks = 0_usize;
    for seed in 0..16_u64 {
      let case = Case::random(seed)?;
      let run = Partitioned::new(&case, &cuts(seed), &gtrs)?;
      let states = run.states()?;
      let parts = run.messages(&states);
      let caches: Vec<SearchCache> = parts.iter().map(|_| SearchCache::new()).collect();
      for edge in run.graph.get_edges() {
        let pruned = edge.key();
        if !MoveBatch::prunable(&run.graph, pruned)? {
          continue;
        }
        let uncached = Placements::new(&run.graph, &run.lengths, pruned, &parts)?.scores(usize::MAX)?;
        let cached =
          Placements::with_cache(&run.graph, &run.lengths, pruned, &parts, Some(&caches), None)?.scores(usize::MAX)?;
        assert_eq!(cached.len(), uncached.len(), "seed {seed} pruned {pruned}");
        for (a, b) in izip!(&cached, &uncached) {
          assert_eq!(a.target, b.target, "seed {seed} pruned {pruned}");
          assert!(
            (a.log_lh.value() - b.log_lh.value()).abs() < 1e-8,
            "seed {seed} pruned {pruned} target {}: cached {} vs uncached {}",
            a.target,
            a.log_lh.value(),
            b.log_lh.value()
          );
        }
      }
      for cache in &caches {
        let (hits, fallbacks) = cache.hub_stats();
        total_hub_hits += hits;
        total_fallbacks += fallbacks;
      }
    }
    assert!(total_hub_hits > 0, "expected hub cache reuse on polytomy trees");

    // Exercise both hub reuse (normal margin) and spread-margin fallback (capped margin) on a
    // wide polytomy, verifying exact agreement with uncached scores on both paths.
    let newick = "((A:0.01,B:0.01):0.01,C:0.2,D:0.2,E:0.2,F:0.2);";
    let fasta = "\
>A\nACGTACGTACGTACGTACGT\n\
>B\nACGGACGTACGTACGTACGT\n\
>C\nTGCATGCATGCATGCATGCA\n\
>D\nACGTACGTACGTACGTACGT\n\
>E\nACGTACGTACGTACGTACGG\n\
>F\nTGCATGCATGCATGCATGCT\n";
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let records = nuc_records(fasta)?;
    let gtr = make_nonuniform_gtr()?;
    let (_, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr,
      FoldTolerance::default(),
    )?;
    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    let parts = [PartitionMessages {
      partition: &recon.partition,
      states: &states,
      gtr: &recon.gtr,
      backward: &recon.edges.backward,
      forward: &recon.edges.forward,
    }];
    let normal_caches = [SearchCache::new()];
    let capped_caches = [SearchCache::with_safety_margin_cap(0.0)];
    for edge in graph.get_edges() {
      let pruned = edge.key();
      if !MoveBatch::prunable(&graph, pruned)? {
        continue;
      }
      let uncached = Placements::new(&graph, &lengths, pruned, &parts)?.scores(usize::MAX)?;
      for caches in [&normal_caches, &capped_caches] {
        let cached = Placements::with_cache(&graph, &lengths, pruned, &parts, Some(caches), None)?.scores(usize::MAX)?;
        assert_eq!(cached.len(), uncached.len());
        for (a, b) in izip!(&cached, &uncached) {
          assert_eq!(a.target, b.target);
          assert!(
            (a.log_lh.value() - b.log_lh.value()).abs() < 1e-8,
            "target {}: cached {} vs uncached {}",
            a.target,
            a.log_lh.value(),
            b.log_lh.value()
          );
        }
      }
    }
    let (normal_hits, _) = normal_caches[0].hub_stats();
    let (_, capped_fallbacks) = capped_caches[0].hub_stats();
    assert!(normal_hits > 0, "expected hub cache hits at wide polytomy");
    assert!(
      total_fallbacks + capped_fallbacks > 0,
      "expected spread-margin fallback path to be exercised (hits={normal_hits}, fallbacks={capped_fallbacks})"
    );
    Ok(())
  }

  /// The edges of the tree with their ends and lengths.
  fn edges_of(refined: &Refined) -> Vec<(GraphEdgeKey, String, u64)> {
    refined
      .graph
      .get_edges()
      .map(|edge| {
        let ends = format!("{:?}", refined.graph.edge_endpoints(edge.key()).ok());
        (
          edge.key(),
          ends,
          refined.lengths.get(edge.key()).map_or(0, |length| length.to_bits()),
        )
      })
      .collect()
  }

  /// The best fitted place of every subtree that has one, best first, with its predicted log-likelihood.
  fn best_moves(run: &Partitioned) -> Result<Vec<(f64, Move)>, Report> {
    let states = run.states()?;
    let messages = run.messages(&states);
    let mut best = vec![];
    for edge in run.graph.get_edges() {
      let placements = run.placements(&messages, edge.key())?;
      if let Some(place) = placements.fitted(usize::MAX, usize::MAX, 3)?.into_iter().next() {
        best.push((
          place.log_lh.value(),
          Move {
            pruned: edge.key(),
            target: place.target,
            lengths: place.lengths,
          },
        ));
      }
    }
    best.sort_by(|a, b| b.0.total_cmp(&a.0));
    Ok(best)
  }

  /// Partitions cut from one alignment: every move gives the log-likelihood of the undivided sites under one model,
  /// and the indels of every edge, assembled over the alignment, are those of the undivided sites.
  #[test]
  fn test_moves_on_partitions_of_one_alignment_keep_its_indels() -> Result<(), Report> {
    // Seed 98 moves a subtree so that a deletion the move writes meets the rest of a deletion split across partitions.
    for seed in (0..N_SHARED_SEEDS).chain([98]) {
      let case = Case::random(seed)?;
      let gtr = case.gtr()?;
      let cuts = cuts(seed);
      let contiguous = cuts
        .iter()
        .tuple_windows()
        .map(|(&start, &end)| (start..end).collect_vec())
        .collect_vec();
      // Codon positions: consecutive columns of a partition lie apart in the alignment.
      let interleaved = (0..3)
        .map(|offset| (offset..N_SITES).step_by(3).collect_vec())
        .collect_vec();
      for (layout, columns) in [("contiguous", contiguous), ("interleaved", interleaved)] {
        let seed = format!("{seed} {layout}");
        // Compared per seed and layout, so that a failure shows a short diff.
        let mut expected = Scores::new();
        let mut actual = Scores::new();
        let whole = Partitioned::new(&case, &[0, N_SITES], std::slice::from_ref(&gtr))?;
        let three = [gtr.clone(), gtr.clone(), gtr.clone()];
        let divided = Partitioned::from_columns(&case, &columns, &three)?.sharing_one_alignment(&columns);
        let record = |scores: &mut Scores, key: &str, run: &Partitioned| -> Result<(), Report> {
          let groups = sparse_alignment_groups(&run.recons)?;
          let [group] = groups.as_slice() else {
            return Err(eyre::eyre!("{key}: {} alignments", groups.len()));
          };
          for edge in run.graph.get_edges() {
            let (_, child) = run.graph.edge_endpoints(edge.key())?;
            let indels = assembled_edge_indels(group, &run.recons, edge.key())?
              .iter()
              .sorted_by_key(|indel| indel.range)
              .map(|indel| format!("{indel}"))
              .join(" ");
            scores.insert(format!("{key}: {} indels {indels}", &run.names[child]), 0.0);
          }
          Ok(())
        };
        record(&mut expected, &format!("seed {seed} before"), &whole)?;
        record(&mut actual, &format!("seed {seed} before"), &divided)?;
        let states = whole.states()?;
        let messages = whole.messages(&states);
        for edge in whole.graph.get_edges() {
          for place in whole.placements(&messages, edge.key())?.scores(usize::MAX)? {
            let (_, target_child) = whole.graph.edge_endpoints(place.target)?;
            let key = format!(
              "seed {seed}: {} -> {}",
              &whole.names[whole.graph.edge_endpoints(edge.key())?.1],
              &whole.names[target_child]
            );
            let applied = Move {
              pruned: edge.key(),
              target: place.target,
              lengths: place.lengths,
            };
            let moved_whole = whole
              .moved(&[applied])
              .map_err(|error| eyre::eyre!("{key}, undivided: {error}"))?
              .ok_or_else(|| eyre::eyre!("{key}: no move"))?;
            let moved_divided = divided
              .moved(&[applied])
              .map_err(|error| eyre::eyre!("{key}, divided: {error}"))?
              .ok_or_else(|| eyre::eyre!("{key}: no move"))?;
            expected.insert(format!("{key}: log_lh"), moved_whole.in_place_log_lh);
            actual.insert(format!("{key}: log_lh"), moved_divided.in_place_log_lh);
            let (mut after_whole, mut after_divided) = (whole.clone_shape(), divided.clone_shape());
            after_whole.advance(moved_whole);
            after_divided.advance(moved_divided);
            record(&mut expected, &key, &after_whole)?;
            record(&mut actual, &key, &after_divided)?;
          }
        }
        // Rounds of batches of the best moves rewrite edges that earlier moves composed.
        let (mut whole, mut divided) = (whole, divided);
        for round in 0..N_ROUNDS {
          let candidates = best_moves(&whole).map_err(|error| eyre::eyre!("seed {seed}, round {round}: {error}"))?;
          let mut moves = vec![];
          for &(_, next) in &candidates {
            moves.push(next);
            if moves.len() > 1
              && whole
                .moved(&moves)
                .map_err(|error| eyre::eyre!("seed {seed}, round {round}: {error}"))?
                .is_none()
            {
              moves.pop();
            }
          }
          if moves.is_empty() {
            break;
          }
          let key = format!("seed {seed}, round {round}");
          let moved_whole = whole
            .moved(&moves)
            .map_err(|error| eyre::eyre!("{key}, undivided: {error}"))?
            .ok_or_else(|| eyre::eyre!("{key}: no move"))?;
          let moved_divided = divided
            .moved(&moves)
            .map_err(|error| eyre::eyre!("{key}, divided: {error}"))?
            .ok_or_else(|| eyre::eyre!("{key}: no move"))?;
          expected.insert(format!("{key}: log_lh"), moved_whole.in_place_log_lh);
          actual.insert(format!("{key}: log_lh"), moved_divided.in_place_log_lh);
          whole.advance(moved_whole);
          divided.advance(moved_divided);
          record(&mut expected, &key, &whole)?;
          record(&mut actual, &key, &divided)?;
        }
        pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
      }
    }
    Ok(())
  }

  const N_SHARED_SEEDS: u64 = 16;

  /// Applies every place and every fitted place of every pruned subtree, with the branch lengths of the tree changed
  /// by `shorten` from the index of the edge, and checks the predicted log-likelihood against a pass over the moved
  /// partitions and against a reconstruction of the moved tree.
  fn check_applied_moves(
    seeds: std::ops::Range<u64>,
    shorten: impl Fn(usize, f64) -> f64 + Copy,
  ) -> Result<(), Report> {
    let mut expected = Scores::new();
    let mut actual = Scores::new();
    for seed in seeds {
      let case = Case::random(seed)?;
      let run = Partitioned::shortened(&case, &cuts(seed), &mixed_gtrs()?, shorten)?;
      let states = run.states()?;
      let messages = run.messages(&states);
      for edge in run.graph.get_edges() {
        let (_, subtree) = run.graph.edge_endpoints(edge.key())?;
        let placements = run.placements(&messages, edge.key())?;
        let starts = placements.scores(usize::MAX)?;
        let fitted = placements.fitted(usize::MAX, usize::MAX, usize::MAX)?;
        for (kind, places) in [("start", starts), ("fitted", fitted)] {
          for place in places {
            let (_, target_child) = run.graph.edge_endpoints(place.target)?;
            let key = format!(
              "seed {seed}: {} -> {} {kind}",
              &run.names[subtree], &run.names[target_child]
            );
            let (in_place, rebuilt) = run
              .applied(Move {
                pruned: edge.key(),
                target: place.target,
                lengths: place.lengths,
              })
              .map_err(|error| eyre::eyre!("{key}: {error}"))?;
            expected.insert(format!("{key} in place"), place.log_lh.value());
            actual.insert(format!("{key} in place"), in_place);
            expected.insert(format!("{key} rebuilt"), place.log_lh.value());
            actual.insert(format!("{key} rebuilt"), rebuilt);
          }
        }
      }
    }
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    Ok(())
  }

  /// Seeds 16 and 21 are the first where a node left without data inherits states from above, below the joined edge
  /// and above it.
  const N_APPLIED_SEEDS: u64 = 22;

  /// The seeds of the tests of partitions, each cut into three partitions.
  const N_PARTITIONED_SEEDS: u64 = 16;

  /// Where the sites of a seed are cut into three partitions, each at least four sites long.
  fn cuts(seed: u64) -> [usize; 4] {
    let mut rng = get_random_number_generator(seed);
    let first_cut = rng.random_range(4..N_SITES - 8);
    [0, first_cut, rng.random_range(first_cut + 4..=N_SITES - 4), N_SITES]
  }

  /// Three models: non-uniform, JC, and JC at a higher rate.
  fn mixed_gtrs() -> Result<Vec<GTR>, Report> {
    Ok(vec![
      make_nonuniform_gtr()?,
      jc69(JC69Params::default())?,
      jc69(JC69Params {
        mu: Some(2.5),
        ..JC69Params::default()
      })?,
    ])
  }

  /// A case with its sites cut into partitions, each under its own model and reconstructed on the tree of the case
  /// with the total length of all.
  struct Moved {
    graph: Graph,
    lengths: EdgeMap<f64>,
    names: NodeNames,
    in_place: Vec<SparseReconstruction>,
    in_place_log_lh: f64,
    rebuilt_log_lh: f64,
  }

  /// The partitions rewritten in place against those rebuilt from the leaves on the same tree: every node has data at
  /// the same positions, the composition of every internal node counts its states with its unknown ranges as unknown,
  /// its gap ranges hold its gaps, those it inherits where it has no data included, and no edge carries an event where
  /// its child has no data.
  fn check_representation(
    graph: &Graph,
    in_place: &[SparseReconstruction],
    rebuilt: &[SparseReconstruction],
  ) -> Result<(), Report> {
    let schedule = GraphSchedule::new(graph)?;
    for (index, (moved, fresh)) in izip!(in_place, rebuilt).enumerate() {
      let partition = &moved.partition;
      for &node in schedule.preorder() {
        let obs = &partition.obs_nodes()[&node];
        if obs.ranges.unknown != fresh.partition.obs_nodes()[&node].ranges.unknown {
          return Err(eyre::eyre!(
            "partition {index}, node {node}: unknown {:?}, rebuilt {:?}",
            obs.ranges.unknown,
            fresh.partition.obs_nodes()[&node].ranges.unknown
          ));
        }
        if graph
          .get_node(node)
          .is_some_and(|node| graph.children_of(node).next().is_some())
        {
          let mut sequence = (*fitch_sequence(partition, &schedule, node)?).clone();
          for &(start, end) in &obs.ranges.unknown {
            sequence[start..end].fill(partition.alphabet.unknown());
          }
          if Composition::with_seq(&sequence, &partition.alphabet) != obs.composition {
            return Err(eyre::eyre!(
              "partition {index}, node {node}: the composition does not count its states"
            ));
          }
          let gap = partition.alphabet.gap();
          let states = fitch_sequence(partition, &schedule, node)?;
          for (pos, &state) in states.iter().enumerate() {
            let in_gaps = obs.ranges.gaps.iter().any(|&(start, end)| (start..end).contains(&pos));
            if (state == gap) != in_gaps {
              return Err(eyre::eyre!(
                "partition {index}, node {node}: state {state} at {pos}, gap ranges {:?}",
                obs.ranges.gaps
              ));
            }
          }
        }
        if let Some((_, edge)) = graph.node_parent(node)?
          && let Some(edge_obs) = partition.obs_edges().get(edge)
        {
          let positions = edge_obs
            .fitch_subs()
            .iter()
            .map(|sub| sub.pos())
            .chain(edge_obs.indels.iter().flat_map(|indel| indel.range.0..indel.range.1));
          for pos in positions {
            if obs
              .ranges
              .unknown
              .iter()
              .any(|&(start, end)| (start..end).contains(&pos))
            {
              return Err(eyre::eyre!(
                "partition {index}: edge {edge} has an event at {pos}, where node {node} has no data"
              ));
            }
          }
        }
      }
    }
    Ok(())
  }

  /// No position where the target child and the subtree share a canonical state that the vertex lacks, against a
  /// canonical state or a gap: there the vertex takes the shared state. Where the subtree has no data, the tie keeps the
  /// state of the parent, so the upper half carries no substitution there.
  fn check_vertex(graph: &Graph, partitions: &[SparseReconstruction], applied: Move) -> Result<(), Report> {
    let schedule = GraphSchedule::new(graph)?;
    let (vertex, subtree) = graph.edge_endpoints(applied.pruned)?;
    let (_, target_child) = graph.edge_endpoints(applied.target)?;
    for (index, part) in partitions.iter().enumerate() {
      let partition = &part.partition;
      let alphabet = &partition.alphabet;
      let [at_vertex, at_child, at_subtree] =
        [vertex, target_child, subtree].map(|node| fitch_sequence(partition, &schedule, node));
      let (at_vertex, at_child, at_subtree) = (at_vertex?, at_child?, at_subtree?);
      let unknown = &partition.obs_nodes()[&subtree].ranges.unknown;
      if let Some((_, upper)) = graph.node_parent(vertex)?
        && let Some(sub) = partition.obs_edges().get(upper).and_then(|obs| {
          obs
            .fitch_subs()
            .iter()
            .find(|sub| unknown.iter().any(|&(start, end)| (start..end).contains(&sub.pos())))
        })
      {
        return Err(eyre::eyre!(
          "partition {index}: the upper half carries {sub}, where the subtree has no data"
        ));
      }
      for (pos, (&v, &c, &s)) in izip!(at_vertex.iter(), at_child.iter(), at_subtree.iter()).enumerate() {
        let shared = c == s && c != v && alphabet.is_canonical(c) && (alphabet.is_canonical(v) || v == alphabet.gap());
        if shared && !unknown.iter().any(|&(start, end)| (start..end).contains(&pos)) {
          return Err(eyre::eyre!(
            "partition {index}: the target child and the subtree share {c} at {pos}, the vertex has {v}"
          ));
        }
      }
    }
    Ok(())
  }

  struct Partitioned {
    total_length: usize,
    newick: String,
    graph: Graph,
    names: NodeNames,
    tree: Tree,
    lengths: EdgeMap<f64>,
    parts: Vec<(String, GTR)>,
    recons: Vec<SparseReconstruction>,
  }

  impl Partitioned {
    fn new(case: &Case, cuts: &[usize], gtrs: &[GTR]) -> Result<Self, Report> {
      Self::shortened(case, cuts, gtrs, |_, length| length)
    }

    /// The case with each partition taking the columns of the alignment listed for it, in order.
    fn from_columns(case: &Case, columns: &[Vec<usize>], gtrs: &[GTR]) -> Result<Self, Report> {
      let parts = izip!(columns, gtrs)
        .map(|(columns, gtr)| (case.fasta_of_columns(columns), gtr.clone()))
        .collect();
      Self::from_parts(case, parts, columns.iter().map(Vec::len).sum(), |_, length| length)
    }

    /// The case with the length of every edge changed by `shorten`, from the index of the edge.
    fn shortened(
      case: &Case,
      cuts: &[usize],
      gtrs: &[GTR],
      shorten: impl Fn(usize, f64) -> f64,
    ) -> Result<Self, Report> {
      let total_length = cuts.last().copied().unwrap_or(0);
      let parts = izip!(cuts.iter().tuple_windows(), gtrs)
        .map(|((&start, &end), gtr)| (case.fasta_of(start, end), gtr.clone()))
        .collect::<Vec<_>>();
      Self::from_parts(case, parts, total_length, shorten)
    }

    fn from_parts(
      case: &Case,
      parts: Vec<(String, GTR)>,
      total_length: usize,
      shorten: impl Fn(usize, f64) -> f64,
    ) -> Result<Self, Report> {
      let newick = case.tree.newick();
      let NwkParse {
        graph,
        branch_lengths,
        names,
        ..
      } = nwk_read(newick.as_bytes())?;
      let branch_lengths: EdgeMap<Option<f64>> = branch_lengths
        .iter()
        .enumerate()
        .map(|(index, (key, length))| (key, length.map(|length| shorten(index, length))))
        .collect();
      let tree = Tree::from_graph(&graph, &names, &branch_lengths)?;
      let lengths: EdgeMap<f64> = branch_lengths
        .iter()
        .map(|(key, length)| (key, length.unwrap_or(0.0)))
        .collect();
      let recons = parts
        .iter()
        .map(|(fasta, gtr)| {
          Ok(
            run_sparse_marginal_with_total_length(
              &graph,
              &branch_lengths,
              &names,
              &nuc_records(fasta)?,
              gtr.clone(),
              FoldTolerance::EXACT,
              Some(total_length),
            )?
            .1,
          )
        })
        .collect::<Result<Vec<_>, Report>>()?;
      Ok(Self {
        total_length,
        newick,
        graph,
        names,
        tree,
        lengths,
        parts,
        recons,
      })
    }

    fn states(&self) -> Result<Vec<PathStates<'_>>, Report> {
      let schedule = GraphSchedule::new(&self.graph)?;
      self
        .recons
        .iter()
        .map(|recon| PathStates::new(&recon.partition, &schedule))
        .collect()
    }

    fn messages<'s>(&'s self, states: &'s [PathStates<'s>]) -> Vec<PartitionMessages<'s>> {
      izip!(&self.recons, states)
        .map(|(recon, states)| PartitionMessages {
          partition: &recon.partition,
          states,
          gtr: &recon.gtr,
          backward: &recon.edges.backward,
          forward: &recon.edges.forward,
        })
        .collect()
    }

    fn placements<'s>(
      &'s self,
      messages: &[PartitionMessages<'s>],
      pruned: GraphEdgeKey,
    ) -> Result<Placements<'s>, Report> {
      Placements::new(&self.graph, &self.lengths, pruned, messages)
    }

    /// The summed log-likelihood after the move, of the partitions rewritten in place and of partitions rebuilt from
    /// the leaves on the moved tree, after checking the partitions rewritten in place against those rebuilt and the
    /// states around the vertex.
    fn applied(&self, applied: Move) -> Result<(f64, f64), Report> {
      let moved = self
        .moved(&[applied])?
        .ok_or_else(|| eyre::eyre!("the move does not apply to the tree"))?;
      check_vertex(&moved.graph, &moved.in_place, applied)?;
      Ok((moved.in_place_log_lh, moved.rebuilt_log_lh))
    }

    /// The moves applied one after another in one batch to copies of the tree and the partitions, whose messages the
    /// passes then rebuild once, next to partitions rebuilt from the leaves on the moved tree, which the partitions
    /// rewritten in place must agree with (`fn check_representation()`). `None` where a move does not apply to the
    /// tree the moves before it left (`MoveBatch::applies()`); any other failure is an error, naming the move.
    fn moved(&self, moves: &[Move]) -> Result<Option<Moved>, Report> {
      let mut graph = self.graph.clone();
      let mut lengths = self.lengths.clone();
      let mut batch = MoveBatch::new(self.recons.clone())?;
      for (number, &next) in moves.iter().enumerate() {
        if !MoveBatch::applies(&graph, next)? {
          return Ok(None);
        }
        let (_, subtree) = graph.edge_endpoints(next.pruned)?;
        let (_, target_child) = graph.edge_endpoints(next.target)?;
        // A node that an earlier move of the batch added has no name yet.
        let name = |node| match self.graph.get_node(node) {
          Some(_) => self.names[node].to_owned(),
          None => format!("{node}"),
        };
        let described = format!(
          "move {number} of {}, {} -> {}",
          moves.len(),
          name(subtree),
          name(target_child)
        );
        batch
          .apply(&mut graph, &mut lengths, next)
          .map_err(|error| eyre::eyre!("{described}: {error}"))?;
      }
      let finished = batch.finish(&mut graph)?;
      let branch_lengths: EdgeMap<Option<f64>> = lengths.iter().map(|(key, &length)| (key, Some(length))).collect();
      let mut names = self.names.clone();
      for node in graph.get_nodes() {
        if self.graph.get_node(node.key()).is_none() {
          names.name_new_node(node.key());
        }
      }
      let mut rebuilt = vec![];
      let mut rebuilt_log_lh = 0.0;
      for (fasta, gtr) in &self.parts {
        let (log_lh, partition) = run_sparse_marginal_with_total_length(
          &graph,
          &branch_lengths,
          &names,
          &nuc_records(fasta)?,
          gtr.clone(),
          FoldTolerance::EXACT,
          Some(self.total_length),
        )?;
        rebuilt_log_lh += log_lh;
        rebuilt.push(partition);
      }
      check_representation(&graph, &rebuilt, &rebuilt).map_err(|error| eyre::eyre!("rebuilt: {error}"))?;
      check_representation(&graph, &finished, &rebuilt)?;
      let mut in_place = vec![];
      let mut in_place_log_lh = 0.0;
      for partition in finished {
        let (partition, log_lh) = partition.marginal_update(&graph, &lengths, &NoopCancel)?;
        in_place_log_lh += log_lh.value();
        in_place.push(partition);
      }
      Ok(Some(Moved {
        graph,
        lengths,
        names,
        in_place,
        in_place_log_lh,
        rebuilt_log_lh,
      }))
    }

    /// The run without its tree and partitions, for `fn advance()` to fill.
    fn clone_shape(&self) -> Self {
      Self {
        total_length: self.total_length,
        newick: self.newick.clone(),
        graph: self.graph.clone(),
        names: self.names.clone(),
        tree: self.tree.clone(),
        lengths: self.lengths.clone(),
        parts: self.parts.clone(),
        recons: vec![],
      }
    }

    /// Takes the tree and the partitions after the moves, for the next round.
    fn advance(&mut self, moved: Moved) {
      self.graph = moved.graph;
      self.lengths = moved.lengths;
      self.names = moved.names;
      self.recons = moved.in_place;
    }

    /// The partitions as parts of one alignment, each at the columns listed for it.
    fn sharing_one_alignment(mut self, columns: &[Vec<usize>]) -> Self {
      let recons = std::mem::take(&mut self.recons);
      self.recons = izip!(0.., recons, columns)
        .map(|(number, recon, columns)| {
          recon.keeping_layout(Some(PartitionLayout {
            number,
            name: None,
            alignment: 0,
            columns: columns.clone(),
            origin: PartitionOrigin::default(),
          }))
        })
        .collect();
      self
    }

    /// The dense log-likelihood of the tree, summed over the partitions.
    fn summed_dense(&self, newick: &str) -> Result<f64, Report> {
      self
        .parts
        .iter()
        .map(|(fasta, gtr)| dense_with_total_length(newick, fasta, gtr, self.total_length))
        .sum()
    }

    /// The places the placements score, their costs, starting lengths and scores, the places within slack zero, the
    /// fitted scores, and the stay and the fitted stay, under `key`.
    fn record(&self, scores: &mut Scores, key: &str, placements: &Placements<'_>) -> Result<(), Report> {
      let target_name = |target| -> Result<&str, Report> {
        let (_, child) = self.graph.edge_endpoints(target)?;
        Ok(&self.names[child])
      };
      for place in placements.scores(usize::MAX)? {
        let place_key = format!("{key} -> {}", target_name(place.target)?);
        let Lengths { above, below, pendant } = place.lengths;
        scores.insert(format!("{place_key} log_lh"), place.log_lh.value());
        scores.insert(format!("{place_key} above"), above);
        scores.insert(format!("{place_key} below"), below);
        scores.insert(format!("{place_key} pendant"), pendant);
        scores.insert(format!("{place_key} cost"), place.cost.to_f64_exact());
      }
      for place in placements.scores_within_slack(usize::MAX, 0)? {
        scores.insert(format!("{key} -> {} within slack 0", target_name(place.target)?), 1.0);
      }
      for place in placements.fitted(usize::MAX, usize::MAX, usize::MAX)? {
        let place_key = format!("{key} -> {} fitted", target_name(place.target)?);
        // Fitted lengths along a flat ridge are barely determined: only the scores are compared.
        scores.insert(format!("{place_key} log_lh"), place.log_lh.value());
      }
      scores.insert(format!("{key} stay"), placements.stay()?.value());
      scores.insert(format!("{key} fitted stay"), placements.fitted_stay()?.log_lh.value());
      Ok(())
    }
  }

  const N_STAR_LEAVES: usize = 1500;

  const N_FITTED_SEEDS: u64 = 24;
  /// The fraction by which a fitted length moves.
  const PERTURBATION: f64 = 0.05;
  /// The step up from a fitted length at or near zero, which a fraction would leave in place.
  const STEP_FROM_ZERO: f64 = 1e-3;

  /// The lengths a fitted length moves to: a fraction down and up, or a step up from zero.
  fn perturbed(length: f64) -> Vec<f64> {
    if length < STEP_FROM_ZERO {
      vec![length + STEP_FROM_ZERO]
    } else {
      vec![length * (1.0 - PERTURBATION), length * (1.0 + PERTURBATION)]
    }
  }
  /// What moving one fitted length may gain: the fit stops when a round gains less than its tolerance.
  const PERTURBED_TOLERANCE: f64 = 1e-9;

  type Scores = BTreeMap<String, f64>;

  struct Checked {
    /// The log-likelihood of the tree and of every rebuilt tree, from dense inference and from the walk.
    expected: Scores,
    actual: Scores,
    /// The gain of every move over the tree, which the walk scores as the stay of the subtree.
    expected_gains: Scores,
    actual_gains: Scores,
    /// For every pruned subtree, the edges outside it whose places change the topology, named by their child node, and
    /// those the walk scored.
    expected_targets: BTreeMap<String, BTreeSet<String>>,
    actual_targets: BTreeMap<String, BTreeSet<String>>,
  }

  fn walk_and_dense(newick: &str, fasta: &str, gtr: &GTR) -> Result<Checked, Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let tree = Tree::from_graph(&graph, &names, &branch_lengths)?;
    let records = nuc_records(fasta)?;
    let (sparse_log_lh, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr.clone(),
      FoldTolerance::EXACT,
    )?;
    let dense_log_lh = dense_of(newick, fasta, gtr)?;
    let mut checked = Checked {
      expected: BTreeMap::from([(format!("tree {newick}"), dense_log_lh)]),
      actual: BTreeMap::from([(format!("tree {newick}"), sparse_log_lh)]),
      expected_gains: BTreeMap::new(),
      actual_gains: BTreeMap::new(),
      expected_targets: BTreeMap::new(),
      actual_targets: BTreeMap::new(),
    };

    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    for edge in graph.get_edges() {
      let (_, subtree) = graph.edge_endpoints(edge.key())?;
      let walk = Walk {
        graph: &graph,
        partition: &recon.partition,
        states: &states,
        gtr: &recon.gtr,
        lengths: &lengths,
        backward: &recon.edges.backward,
        forward: &recon.edges.forward,
        pruned: edge.key(),
      };
      let pruned = tree.index(&names[subtree])?;
      let inside = tree.nodes_below(pruned);
      // A place that gives back the leaf bipartitions of the tree gives back its unrooted topology: it is the stay.
      let splits = tree.splits();
      let moved = |target: usize| {
        tree.moved(
          pruned,
          target,
          tree.nodes[target].length / 2.0,
          tree.nodes[pruned].length,
        )
      };
      let stay = walk.stay()?.value();
      checked
        .expected
        .insert(format!("stay of {}", &names[subtree]), dense_log_lh);
      checked.actual.insert(format!("stay of {}", &names[subtree]), stay);
      checked.expected_targets.insert(
        names[subtree].to_owned(),
        (0..tree.nodes.len())
          .filter(|&node| node != tree.root && !inside.contains(&node) && moved(node).splits() != splits)
          .map(|node| tree.nodes[node].name.clone())
          .collect(),
      );
      let reached = checked.actual_targets.entry(names[subtree].to_owned()).or_default();
      for place in walk
        .scores(usize::MAX)
        .map_err(|e| eyre::eyre!("pruning {}: {e}", &names[subtree]))?
      {
        let (_, target_child) = graph.edge_endpoints(place.target)?;
        reached.insert(names[target_child].to_owned());
        let target = tree.index(&names[target_child])?;
        let rebuilt = tree
          .moved(pruned, target, place.lengths.above, place.lengths.pendant)
          .newick();
        let key = format!("{} -> {}: {rebuilt}", &names[subtree], &names[target_child]);
        let expected = dense_of(&rebuilt, fasta, gtr)?;
        checked.expected_gains.insert(key.clone(), expected - dense_log_lh);
        checked.actual_gains.insert(key.clone(), place.log_lh.value() - stay);
        // The two arms of the split edge add up to its length.
        checked
          .expected
          .insert(format!("split of {key}"), tree.nodes[target].length);
        checked
          .actual
          .insert(format!("split of {key}"), place.lengths.above + place.lengths.below);
        checked.expected.insert(key.clone(), expected);
        checked.actual.insert(key, place.log_lh.value());
      }
    }
    Ok(checked)
  }

  fn dense_of(newick: &str, fasta: &str, gtr: &GTR) -> Result<f64, Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    Ok(run_dense_marginal(&graph, &branch_lengths, &names, &nuc_records(fasta)?, gtr.clone())?.0)
  }

  /// The dense log-likelihood of one partition of a run whose partitions have `total_length` sites in all.
  fn dense_with_total_length(newick: &str, fasta: &str, gtr: &GTR, total_length: usize) -> Result<f64, Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let records = nuc_records(fasta)?;
    Ok(
      run_dense_marginal_with_total_length(
        &graph,
        &branch_lengths,
        &names,
        &records,
        gtr.clone(),
        Some(total_length),
      )?
      .0,
    )
  }

  /// A random small tree with sequences evolved along it, then marred by missing data.
  struct Case {
    tree: Tree,
    seqs: BTreeMap<String, Vec<u8>>,
    nonuniform: bool,
  }

  impl Case {
    fn random(seed: u64) -> Result<Self, Report> {
      let mut rng = get_random_number_generator(seed);
      let n_leaves = rng.random_range(4..=10);
      let tree = Tree::random(&mut rng, n_leaves);
      let mut seqs = BTreeMap::new();
      let root: Vec<u8> = std::iter::repeat_with(|| BASES[rng.random_range(0..4)])
        .take(N_SITES)
        .collect();
      tree.evolve(&mut rng, tree.root, root, &mut seqs);
      // Up to three events on clades, which nest and overlap: a deletion in the clade, which above a whole
      // neighbourhood leaves the walk inside the deleted range; an insertion, a stretch that only the clade has; and a
      // stretch, up to the whole sequence, that the clade has no data at.
      for _ in 0..rng.random_range(0..=3) {
        let clade = rng.random_range(0..tree.nodes.len());
        let below = tree.leaves_below(clade);
        let (letter, leaves, max_len) = match rng.random_range(0..3) {
          0 => (b'-', below, 10),
          1 => (
            b'-',
            tree
              .leaves_below(tree.root)
              .into_iter()
              .filter(|leaf| !below.contains(leaf))
              .collect(),
            10,
          ),
          _ => (b'N', below, N_SITES),
        };
        let (start, end) = random_run(&mut rng, max_len);
        for leaf in leaves {
          if let Some(seq) = seqs.get_mut(&tree.nodes[leaf].name) {
            seq[start..end].fill(letter);
          }
        }
      }
      for seq in seqs.values_mut() {
        if rng.random_bool(0.3) {
          let (start, end) = random_run(&mut rng, 6);
          seq[start..end].fill(b'-');
        }
        if rng.random_bool(0.3) {
          let (start, end) = random_run(&mut rng, 6);
          seq[start..end].fill(b'N');
        }
        if rng.random_bool(0.3) {
          let pos = rng.random_range(0..N_SITES);
          seq[pos] = b"RYKMSW"[rng.random_range(0..6)];
        }
      }
      Ok(Self {
        tree,
        seqs,
        nonuniform: seed % 2 == 1,
      })
    }

    fn gtr(&self) -> Result<GTR, Report> {
      if self.nonuniform {
        make_nonuniform_gtr()
      } else {
        jc69(JC69Params::default())
      }
    }

    fn fasta(&self) -> String {
      self
        .seqs
        .iter()
        .map(|(name, seq)| format!(">{name}\n{}\n", String::from_utf8_lossy(seq)))
        .join("")
    }

    /// The alignment of the sites from `start` to `end`.
    fn fasta_of_columns(&self, columns: &[usize]) -> String {
      self
        .seqs
        .iter()
        .map(|(name, seq)| {
          let states = columns.iter().map(|&column| seq[column]).collect_vec();
          format!(">{name}\n{}\n", String::from_utf8_lossy(&states))
        })
        .join("")
    }

    fn fasta_of(&self, start: usize, end: usize) -> String {
      self
        .seqs
        .iter()
        .map(|(name, seq)| format!(">{name}\n{}\n", String::from_utf8_lossy(&seq[start..end])))
        .join("")
    }
  }

  const BASES: [u8; 4] = *b"ACGT";

  fn random_run(rng: &mut impl RngExt, max_len: usize) -> (usize, usize) {
    let len = rng.random_range(2..=max_len);
    let start = rng.random_range(0..=N_SITES - len);
    (start, start + len)
  }

  #[derive(Clone)]
  struct TreeNode {
    name: String,
    children: Vec<usize>,
    parent: Option<usize>,
    /// The length of the edge into the node.
    length: f64,
  }

  /// A tree on the side of the test, from which both the original and the rebuilt trees are written as Newick, so
  /// that the expected log-likelihoods never pass through the graph the walk reads.
  #[derive(Clone)]
  struct Tree {
    nodes: Vec<TreeNode>,
    root: usize,
  }

  impl Tree {
    /// Grows a tree leaf by leaf: mostly by splitting a random edge, sometimes by adding a child to an internal node,
    /// which makes polytomies.
    fn random(rng: &mut impl RngExt, n_leaves: usize) -> Self {
      let mut tree = Self { nodes: vec![], root: 0 };
      let root = tree.add("n0", None, 0.0);
      let a = tree.add("L0", Some(root), random_length(rng));
      let b = tree.add("L1", Some(root), random_length(rng));
      tree.nodes[root].children = vec![a, b];
      for leaf in 2..n_leaves {
        let internal = (0..tree.nodes.len())
          .filter(|&node| !tree.nodes[node].children.is_empty())
          .collect_vec();
        if rng.random_bool(0.25) {
          let parent = internal[rng.random_range(0..internal.len())];
          let child = tree.add(&format!("L{leaf}"), Some(parent), random_length(rng));
          tree.nodes[parent].children.push(child);
        } else {
          let edges = (0..tree.nodes.len()).filter(|&node| node != tree.root).collect_vec();
          let below = edges[rng.random_range(0..edges.len())];
          let name = format!("n{}", tree.nodes.len());
          let at = rng.random_range(0.1..0.9) * tree.nodes[below].length;
          let new = tree.split(below, at, &name);
          let child = tree.add(&format!("L{leaf}"), Some(new), random_length(rng));
          tree.nodes[new].children.push(child);
        }
      }
      tree
    }

    /// The same tree as the graph, with the names of its nodes, every one of which must be named.
    fn from_graph(graph: &Graph, names: &NodeNames, lengths: &EdgeMap<Option<f64>>) -> Result<Self, Report> {
      let mut tree = Self { nodes: vec![], root: 0 };
      let mut index = BTreeMap::new();
      for node in graph.get_nodes() {
        index.insert(node.key(), tree.add(&names[node.key()], None, 0.0));
      }
      for edge in graph.get_edges() {
        let (parent, child) = graph.edge_endpoints(edge.key())?;
        let (parent, child) = (index[&parent], index[&child]);
        tree.nodes[child].parent = Some(parent);
        tree.nodes[child].length = lengths[edge.key()].unwrap_or(0.0);
        tree.nodes[parent].children.push(child);
      }
      tree.root = index[&graph.root_key()?];
      Ok(tree)
    }

    fn add(&mut self, name: &str, parent: Option<usize>, length: f64) -> usize {
      self.nodes.push(TreeNode {
        name: name.to_owned(),
        children: vec![],
        parent,
        length,
      });
      self.nodes.len() - 1
    }

    /// Splits the edge into `below` at distance `at` from its upper end with a new node, and returns the new node.
    fn split(&mut self, below: usize, at: f64, name: &str) -> usize {
      let parent = self.nodes[below].parent.expect("the root has no edge to split");
      let new = self.add(name, Some(parent), at);
      for child in &mut self.nodes[parent].children {
        if *child == below {
          *child = new;
        }
      }
      self.nodes[below].parent = Some(new);
      self.nodes[below].length -= at;
      self.nodes[new].children.push(below);
      new
    }

    fn index(&self, name: &str) -> Result<usize, Report> {
      self
        .nodes
        .iter()
        .position(|node| node.name == name)
        .ok_or_else(|| eyre::eyre!("no node {name}"))
    }

    fn nodes_below(&self, node: usize) -> BTreeSet<usize> {
      std::iter::once(node)
        .chain(
          self.nodes[node]
            .children
            .iter()
            .flat_map(|&child| self.nodes_below(child)),
        )
        .collect()
    }

    /// The leaf bipartitions of the unrooted tree, each as the side without the first leaf by name.
    fn splits(&self) -> BTreeSet<BTreeSet<String>> {
      let leaves = self.leaves_below(self.root);
      let first = leaves.iter().map(|&leaf| self.nodes[leaf].name.clone()).min();
      (0..self.nodes.len())
        .filter(|&node| node != self.root)
        .map(|node| {
          let below = self
            .leaves_below(node)
            .into_iter()
            .map(|leaf| self.nodes[leaf].name.clone())
            .collect::<BTreeSet<_>>();
          if first.as_ref().is_some_and(|first| below.contains(first)) {
            leaves
              .iter()
              .map(|&leaf| self.nodes[leaf].name.clone())
              .filter(|name| !below.contains(name))
              .collect()
          } else {
            below
          }
        })
        .filter(|side| side.len() > 1 && side.len() + 1 < leaves.len())
        .collect()
    }

    fn leaves_below(&self, node: usize) -> Vec<usize> {
      if self.nodes[node].children.is_empty() {
        return vec![node];
      }
      self.nodes[node]
        .children
        .iter()
        .flat_map(|&child| self.leaves_below(child))
        .collect()
    }

    fn evolve(&self, rng: &mut impl RngExt, node: usize, seq: Vec<u8>, seqs: &mut BTreeMap<String, Vec<u8>>) {
      if self.nodes[node].children.is_empty() {
        seqs.insert(self.nodes[node].name.clone(), seq);
        return;
      }
      for &child in &self.nodes[node].children {
        let p = 0.75 * (1.0 - (-4.0 / 3.0 * self.nodes[child].length).exp());
        let child_seq = seq
          .iter()
          .map(|&base| {
            if rng.random_bool(p) {
              BASES[rng.random_range(0..4)]
            } else {
              base
            }
          })
          .collect();
        self.evolve(rng, child, child_seq, seqs);
      }
    }

    /// The tree with the subtree of `pruned` moved onto the edge into `target`, joined at distance `at` below the
    /// upper end of that edge, on a pendant edge of length `pendant`. The node the subtree leaves stays, with whatever
    /// neighbours remain, as the walk sees it, except a root left with one child, which is dropped with its edge: under
    /// a reversible model with the stationary prior at the root, neither changes the likelihood.
    /// The same, with the lengths from `NEW` up and down the split edge both given.
    fn moved_at(&self, pruned: usize, target: usize, above: f64, below: f64, pendant: f64) -> Self {
      let mut tree = self.moved(pruned, target, above, pendant);
      tree.nodes[target].length = below;
      if let Ok(new) = tree.index("NEW") {
        tree.nodes[new].length = above;
      }
      tree
    }

    fn moved(&self, pruned: usize, target: usize, at: f64, pendant: f64) -> Self {
      let mut tree = self.clone();
      let parent = tree.nodes[pruned].parent.expect("the root is not pruned");
      tree.nodes[parent].children.retain(|&child| child != pruned);
      let new = tree.split(target, at, "NEW");
      tree.nodes[new].children.push(pruned);
      tree.nodes[pruned].parent = Some(new);
      tree.nodes[pruned].length = pendant;
      while tree.nodes[tree.root].children.len() == 1 {
        let child = tree.nodes[tree.root].children[0];
        tree.nodes[child].parent = None;
        tree.root = child;
      }
      tree
    }

    fn newick(&self) -> String {
      format!("{};", self.newick_of(self.root))
    }

    fn newick_of(&self, node: usize) -> String {
      let TreeNode {
        name, children, length, ..
      } = &self.nodes[node];
      let label = if node == self.root {
        name.clone()
      } else {
        format!("{name}:{length}")
      };
      if children.is_empty() {
        label
      } else {
        format!(
          "({}){label}",
          children.iter().map(|&child| self.newick_of(child)).join(",")
        )
      }
    }
  }

  fn random_length(rng: &mut impl RngExt) -> f64 {
    rng.random_range(0.02..0.3)
  }

  /// Cases the random ones found, kept with the smallest data that shows them.
  #[rstest]
  #[case::seed_16(
    "(((L0:0.015,(L2:0.11,(L3:0.23,L4:0.074)n7:0.034)n5:0.18)n3:0.036,L5:0.16)n9:0.0098,L1:0.11)n0;",
    ">L0\nCAGGCGGTGC------CGCGAAAA\n>L1\nCAGGCAGTGNN----CAGCGAAKA\n>L2\nCAGAMG---CCCAACTCGCGAAAA\n>L3\nNNNNNNNNN---------NTAAAC\n>L4\nNNNNNNNNN---------NGAAAA\n>L5\nCAGCCGGTCG-----CCACGAAAA\n"
  )]
  #[case::seed_3(
    "(L0:0.2,((L1:0.21,L2:0.07)n3:0.04,L3:0.18)n5:0.006)n0;",
    ">L0\nCCCACACTGCCATTAAGACTCGCG\n>L1\nACCGCA------NNNNWACTGTCT\n>L2\nACCGCW------ATGTGACTCGCT\n>L3\nACCACATTA----TGTGACTCGCT\n"
  )]
  fn test_found_cases_give_the_dense_log_lh_of_the_rebuilt_tree(
    #[case] newick: &str,
    #[case] fasta: &str,
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    let gtr = if nonuniform {
      make_nonuniform_gtr()?
    } else {
      jc69(JC69Params::default())?
    };
    let checked = walk_and_dense(newick, fasta, &gtr)?;
    assert_eq!(checked.expected_targets, checked.actual_targets);
    pretty_assert_map_abs_diff_eq!(checked.expected, checked.actual, epsilon = 1e-9);
    pretty_assert_map_abs_diff_eq!(checked.expected_gains, checked.actual_gains, epsilon = 1e-9);
    Ok(())
  }

  #[test]
  fn test_outside_message_strategies_agree_across_polytomy_with_indels_and_zero_edge() -> Result<(), Report> {
    use crate::partition::marginal::sparse::placement::{PartitionMessages, Placements, SearchCache};

    // Polytomy hub (5 children including a zero-length edge and an internal clade) + sister clade,
    // with indels, missing data, and nonuniform GTR.
    let newick =
      "((L1:0.0,L2:0.03,L3:0.04,L4:0.02,(I1:0.05,I2:0.06)sub:0.04)poly:0.05,(O1:0.08,O2:0.07)out:0.05)root;";
    let fasta = "\
>L1\nAACCCC----GGGGTTTTAAACCC\n\
>L2\nAACCCC----GGGGTTATAAACCC\n\
>L3\nAACCGC----GGGGTTTTAAACCA\n\
>L4\nNNNNNN----GGGGTTTTAAACCC\n\
>I1\nAACCCCAAAAGGGGTTTTAAAGCC\n\
>I2\nAACCCCAAAAGGGGTTTTAAAGCT\n\
>O1\nTTTCCC----GGGGTTTTAAACCC\n\
>O2\nTTTCCG----GGGGTTTTAAACCG\n";
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(k, v)| (k, v.unwrap_or(0.0)))
      .collect();
    let records = nuc_records(fasta)?;
    let gtr = make_nonuniform_gtr()?;
    let (_, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr.clone(),
      FoldTolerance::default(),
    )?;
    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    let pm = PartitionMessages {
      partition: &recon.partition,
      states: &states,
      gtr: &gtr,
      backward: &recon.edges.backward,
      forward: &recon.edges.forward,
    };
    let parts = [pm];

    // Test pruning both a leaf on the polytomy (`L2`) and an internal clade (`sub`), exercising both directions.
    let cache_normal = [SearchCache::new()];
    let cache_rejected = [SearchCache::with_safety_margin_cap(0.0)];
    for tip in ["L2", "sub", "O1"] {
      let pruned = graph
        .get_edges()
        .map(|e| e.key())
        .find(|&e| graph.edge_endpoints(e).is_ok_and(|(_, child)| &names[child] == tip))
        .ok_or_else(|| eyre::eyre!("edge for {tip} not found"))?;
      let direct = Placements::new(&graph, &lengths, pruned, &parts)?.scores_dividing_from(10, usize::MAX)?;
      let fresh_full = Placements::new(&graph, &lengths, pruned, &parts)?.scores_dividing_from(10, 2)?;
      let cached = Placements::with_cache(&graph, &lengths, pruned, &parts, Some(&cache_normal), None)?
        .scores_dividing_from(10, 2)?;
      let rejected = Placements::with_cache(&graph, &lengths, pruned, &parts, Some(&cache_rejected), None)?
        .scores_dividing_from(10, 2)?;

      assert!(!direct.is_empty());
      for (label, other) in [
        ("fresh_full", &fresh_full),
        ("cached_hub", &cached),
        ("rejected_hub", &rejected),
      ] {
        assert_eq!(other.len(), direct.len(), "{tip}/{label} target count");
        for (a, b) in izip!(&direct, other) {
          assert_eq!(a.target, b.target, "{tip}/{label} target order");
          assert_eq!(a.lengths, b.lengths, "{tip}/{label} starting lengths");
          assert!(
            (a.log_lh.value() - b.log_lh.value()).abs() < 1e-8,
            "{tip}/{label} score mismatch at {:?}: {} vs {}",
            a.target,
            a.log_lh.value(),
            b.log_lh.value()
          );
        }
      }
    }
    let (hits, _) = cache_normal[0].hub_stats();
    let (_, fallbacks) = cache_rejected[0].hub_stats();
    assert!(hits > 0, "expected cached hub reuse hits");
    assert!(fallbacks > 0, "expected rejected hub fallbacks under zero margin cap");
    Ok(())
  }

  /// Exercises `TargetInfo` metadata reuse across ties, zero-length endpoints, identical siblings,
  /// missing/deleted ranges, and interleaved (codon-position) partitions.
  #[test]
  fn test_target_metadata_matches_dense_across_ties_zero_arms_siblings_missing_and_interleaved_partitions()
  -> Result<(), Report> {
    // Part A: Dedicated tie-breaking case (`zero_arms = false`) where symmetric targets `T1` and `T2`
    // both survive the cost filter with an exact bit-identical `total_cmp` tie, while traversal order
    // visits `T2` (larger `GraphEdgeKey`) before `T1` (smaller `GraphEdgeKey`). Removing the secondary
    // `a.target.cmp(&b.target)` comparator in `fitted_with` would preserve traversal order and fail.
    {
      // After pruning `M`, the remaining tree `((T1:0.04,A1:0.04)c1:0.10,(T2:0.04,A2:0.04)c2:0.10)root`
      // is exact mirror-symmetric. `T1` appears earlier in Newick order (`e_t1 < e_t2`), while walking
      // from `c1m` takes `Step::Up` to `root -> c2 -> T2` before `Step::Down` into `c1 -> T1`.
      let tie_newick =
        "(((T1:0.04,A1:0.04)c1:0.05,M:0.05)c1m:0.05,(T2:0.04,A2:0.04)c2:0.10)root;";
      let tie_seqs = BTreeMap::from(
        [
          ("T1", "ACGTACGTACGTACTTTTTTACGT"),
          ("A1", "ACGTACGTACGTACGTACGTACGT"),
          ("T2", "ACGTACGTACGTACTTTTTTACGT"),
          ("A2", "ACGTACGTACGTACGTACGTACGT"),
          ("M", "ACGTACNNNNNN--TTTTTTACGT"),
        ]
        .map(|(name, seq)| (name.to_owned(), seq.as_bytes().to_vec())),
      );
      let NwkParse {
        graph,
        branch_lengths,
        names,
        ..
      } = nwk_read(tie_newick.as_bytes())?;
      let case = Case {
        tree: Tree::from_graph(&graph, &names, &branch_lengths)?,
        seqs: tie_seqs,
        nonuniform: true,
      };
      let n_sites = 24;
      let interleaved = (0..3)
        .map(|offset| (offset..n_sites).step_by(3).collect_vec())
        .collect_vec();
      let gtrs = mixed_gtrs()?;
      let run = Partitioned::from_columns(&case, &interleaved, &gtrs)?.sharing_one_alignment(&interleaved);
      let states = run.states()?;
      let messages = run.messages(&states);
      let edge_of = |tip: &str| -> Result<GraphEdgeKey, Report> {
        run
          .graph
          .get_edges()
          .map(|edge| edge.key())
          .find(|&key| run.graph.edge_endpoints(key).is_ok_and(|(_, child)| &run.names[child] == tip))
          .ok_or_else(|| eyre::eyre!("edge for {tip} not found"))
      };
      let (e_m, e_t1, e_t2) = (edge_of("M")?, edge_of("T1")?, edge_of("T2")?);
      assert!(
        e_t1 < e_t2,
        "expected Newick order to assign e_t1 ({e_t1:?}) < e_t2 ({e_t2:?})"
      );

      let placements = run.placements(&messages, e_m)?;
      let scored = placements.scores_within_slack(10, 0)?;
      let trav_t1 = scored
        .iter()
        .position(|p| p.target == e_t1)
        .ok_or_else(|| eyre::eyre!("T1 must survive cost filter"))?;
      let trav_t2 = scored
        .iter()
        .position(|p| p.target == e_t2)
        .ok_or_else(|| eyre::eyre!("T2 must survive cost filter"))?;
      assert!(
        trav_t2 < trav_t1,
        "traversal order must visit T2 ({trav_t2}) before T1 ({trav_t1}) so key order opposes traversal order"
      );

      let no_zero_arms = FitSettings {
        zero_arms: false,
        ..RoundSettings::search(10, 0, 1e-4).fit
      };
      let fitted = placements.fitted_with(10, 0, 10, &no_zero_arms)?;
      let rescored: BTreeMap<GraphEdgeKey, Placement> = rescoring_fitted(|| {
        placements.fitted_with(10, 0, 10, &no_zero_arms)
      })?
      .into_iter()
      .map(|place| (place.target, place))
      .collect();
      assert_eq!(fitted.len(), rescored.len());
      for place in &fitted {
        let re = rescored
          .get(&place.target)
          .ok_or_else(|| eyre::eyre!("rescored output missing target {:?}", place.target))?;
        assert_eq!(place.cost, re.cost);
        assert_eq!(place.lengths, re.lengths);
        assert!((place.log_lh.value() - re.log_lh.value()).abs() < 1e-8);
      }

      let fit_t1 = fitted
        .iter()
        .position(|p| p.target == e_t1)
        .ok_or_else(|| eyre::eyre!("T1 must appear in zero_arms=false fitted output"))?;
      let fit_t2 = fitted
        .iter()
        .position(|p| p.target == e_t2)
        .ok_or_else(|| eyre::eyre!("T2 must appear in zero_arms=false fitted output"))?;
      assert_eq!(
        fitted[fit_t1].log_lh.value().total_cmp(&fitted[fit_t2].log_lh.value()),
        std::cmp::Ordering::Equal,
        "symmetric targets T1 and T2 must produce an exact total_cmp tie"
      );
      assert!(
        fit_t1 < fit_t2,
        "exact ties must be ordered by ascending target key (T1 at {fit_t1} before T2 at {fit_t2})"
      );
    }

    // Part B: Polytomy with three identical zero-length siblings (S1, S2, S3), zero-length endpoint
    // merging (`zero_arms = true`), missing/deleted ranges, and interleaved codon-position partitions.
    let newick = "((S1:0.0,S2:0.0,S3:0.0,(A:0.05,M:0.05)am:0.08)poly:0.06,((T1:0.04,T2:0.04)tie:0.05,D:0.04)out:0.06)root;";
    let seqs = BTreeMap::from(
      [
        ("S1", "ACGTACGTACGTACGTACGTACGT"),
        ("S2", "ACGTACGTACGTACGTACGTACGT"),
        ("S3", "ACGTACGTACGTACGTACGTACGT"),
        ("A", "ACGTTTGTACGTACGTACGTACGT"),
        ("M", "ACGTACNNNNNN------TTTTTT"),
        // T1 and T2 each carry a distinct derived substitution from `tie` that `M` does not share
        // (pos 0: A->C on T1; pos 1: C->G on T2), so both edges have `changes = 1`, `near_only = 0`,
        // `far_only = 1`, giving `above == 0.0` (attaching at their shared upper endpoint `tie`)
        // with zero parsimony cost for `M`.
        ("T1", "CCGTACGTACGTACGTACTTTTTT"),
        ("T2", "AGGTACGTACGTACGTACTTTTTT"),
        ("D", "ACGTACGTACGTACGTACGTTTTT"),
      ]
      .map(|(name, seq)| (name.to_owned(), seq.as_bytes().to_vec())),
    );
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let case = Case {
      tree: Tree::from_graph(&graph, &names, &branch_lengths)?,
      seqs,
      nonuniform: true,
    };
    let n_sites = 24;
    let interleaved = (0..3)
      .map(|offset| (offset..n_sites).step_by(3).collect_vec())
      .collect_vec();
    let gtrs = mixed_gtrs()?;
    let run = Partitioned::from_columns(&case, &interleaved, &gtrs)?.sharing_one_alignment(&interleaved);
    let states = run.states()?;
    let messages = run.messages(&states);
    let settings = RoundSettings::search(10, 0, 1e-4);

    let edge_of = |tip: &str| -> Result<GraphEdgeKey, Report> {
      run
        .graph
        .get_edges()
        .map(|edge| edge.key())
        .find(|&key| run.graph.edge_endpoints(key).is_ok_and(|(_, child)| &run.names[child] == tip))
        .ok_or_else(|| eyre::eyre!("edge for {tip} not found"))
    };
    let (e_m, e_t1, e_t2) = (edge_of("M")?, edge_of("T1")?, edge_of("T2")?);
    let (tie_parent_1, _) = run.graph.edge_endpoints(e_t1)?;
    let (tie_parent_2, _) = run.graph.edge_endpoints(e_t2)?;
    assert_eq!(tie_parent_1, tie_parent_2);

    // Mandatory zero_arms=true endpoint-merge check: both T1 and T2 survive the cost filter with
    // `above <= 0.0` (attaching at `tie`), so exactly one representative for node `tie` survives
    // (the highest-scoring placement in `m_scored` attaching at `tie`) and every duplicate is absent.
    let m_placements = run.placements(&messages, e_m)?;
    let mut m_scored = m_placements.scores_within_slack(10, 0)?;
    m_scored.sort_by(|a, b| b.log_lh.value().total_cmp(&a.log_lh.value()));
    let s1 = m_scored
      .iter()
      .find(|p| p.target == e_t1)
      .ok_or_else(|| eyre::eyre!("T1 must survive cost filter before endpoint merge"))?;
    let s2 = m_scored
      .iter()
      .find(|p| p.target == e_t2)
      .ok_or_else(|| eyre::eyre!("T2 must survive cost filter before endpoint merge"))?;
    assert!(
      s1.lengths.above <= 0.0 && s2.lengths.above <= 0.0,
      "both T1 and T2 must attach at their shared upper endpoint `tie`"
    );
    let mut at_tie = Vec::new();
    for place in &m_scored {
      let (upper, lower) = run.graph.edge_endpoints(place.target)?;
      let endpoint = if place.lengths.above <= 0.0 {
        Some(upper)
      } else if place.lengths.below <= 0.0 {
        Some(lower)
      } else {
        None
      };
      if endpoint == Some(tie_parent_1) {
        at_tie.push(place.target);
      }
    }
    assert!(
      at_tie.len() >= 2 && at_tie.contains(&e_t1) && at_tie.contains(&e_t2),
      "expected at least two eligible placements (including T1 and T2) attaching at `tie`, got {at_tie:?}"
    );
    let expected_survivor = at_tie[0];
    let expected_dropped = &at_tie[1..];

    let (m_fitted, audit) = audit_zero_arms(|| m_placements.fitted_with(10, 0, 10, &settings.fit));
    let m_fitted = m_fitted?;
    let m_rescored: BTreeMap<GraphEdgeKey, Placement> = rescoring_fitted(|| {
      m_placements.fitted_with(10, 0, 10, &settings.fit)
    })?
    .into_iter()
    .map(|place| (place.target, place))
    .collect();
    assert_eq!(m_fitted.len(), m_rescored.len());
    for place in &m_fitted {
      let re = m_rescored
        .get(&place.target)
        .ok_or_else(|| eyre::eyre!("rescored output missing target {:?}", place.target))?;
      assert_eq!(place.cost, re.cost);
      assert_eq!(place.lengths, re.lengths);
      assert!((place.log_lh.value() - re.log_lh.value()).abs() < 1e-8);
    }
    assert!(
      audit.merged >= expected_dropped.len(),
      "expected at least {} merged endpoint duplicates, got {}",
      expected_dropped.len(),
      audit.merged
    );
    assert!(
      m_fitted.iter().any(|p| p.target == expected_survivor),
      "endpoint-merge representative {expected_survivor:?} must survive"
    );
    for &dropped in expected_dropped {
      assert!(
        !m_fitted.iter().any(|p| p.target == dropped),
        "endpoint-merge duplicate {dropped:?} must be absent"
      );
    }

    // Verify every prunable edge matches the dense oracle at fitted lengths under zero_arms=true.
    let mut expected = Scores::new();
    let mut actual = Scores::new();
    for edge in run.graph.get_edges() {
      let (_, subtree) = run.graph.edge_endpoints(edge.key())?;
      let pruned_idx = run.tree.index(&run.names[subtree])?;
      let placements = run.placements(&messages, edge.key())?;
      let fitted = placements.fitted_with(10, 0, 3, &settings.fit)?;
      for (first, second) in fitted.iter().tuple_windows() {
        let ord = second
          .log_lh
          .value()
          .total_cmp(&first.log_lh.value())
          .then_with(|| first.target.cmp(&second.target));
        assert!(
          ord != std::cmp::Ordering::Greater,
          "fitted results must be deterministically sorted"
        );
      }
      for place in fitted {
        let (_, target_child) = run.graph.edge_endpoints(place.target)?;
        let target_idx = run.tree.index(&run.names[target_child])?;
        let key = format!("{} -> {}", &run.names[subtree], &run.names[target_child]);
        let Lengths { above, below, pendant } = place.lengths;
        let moved_nwk = run.tree.moved_at(pruned_idx, target_idx, above, below, pendant).newick();
        expected.insert(key.clone(), run.summed_dense(&moved_nwk)?);
        actual.insert(key, place.log_lh.value());
      }
    }
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-8);

    // Verify cached + sibling-deduplicated candidate selection matches uncached search on interleaved partitions.
    let refined = Refined::new(run.graph.clone(), run.lengths.clone(), run.recons.clone(), &NoopCancel)?;
    let cached_selected = select(&refined.graph, &refined.candidates(&settings)?, settings.margin)?;
    let mut uncached = vec![];
    refined.with_messages(|parts| {
      for edge in refined.graph.get_edges() {
        let pruned = edge.key();
        if !MoveBatch::prunable(&refined.graph, pruned)? {
          continue;
        }
        let placements = Placements::new(&refined.graph, &refined.lengths, pruned, parts)?;
        let fit = FitSettings {
          fit_above: refined.log_lh + settings.min_gain - settings.fit_margin,
          ..settings.fit
        };
        for place in placements.fitted_with(settings.radius, settings.slack, settings.shortlist, &fit)? {
          let gain = place.log_lh.value() - refined.log_lh;
          if gain > settings.min_gain {
            uncached.push(Candidate {
              mv: Move {
                pruned,
                target: place.target,
                lengths: place.lengths,
              },
              gain,
            });
          }
        }
      }
      Ok(())
    })?;
    uncached.sort_by(|a, b| {
      b.gain
        .total_cmp(&a.gain)
        .then_with(|| (a.mv.pruned, a.mv.target).cmp(&(b.mv.pruned, b.mv.target)))
    });
    let uncached_selected = select(&refined.graph, &uncached, settings.margin)?;
    assert_eq!(cached_selected.chosen.len(), uncached_selected.chosen.len());
    for (a, b) in izip!(&cached_selected.chosen, &uncached_selected.chosen) {
      assert_eq!((a.mv.pruned, a.mv.target), (b.mv.pruned, b.mv.target));
      assert!((a.gain - b.gain).abs() < 1e-8);
    }
    Ok(())
  }
}
