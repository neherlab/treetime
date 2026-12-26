#[cfg(test)]
pub(super) mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::optimize::__tests__::test_convergence::test_convergence_support::tests::{
    TREE_NEWICK, setup_reconstruction, simple_alignment,
  };
  use crate::optimize::dispatch::{guess_initial_branch_lengths, optimize_edge_lengths};
  use crate::optimize::gather::{InitialGuessEvidence, gather_edge_contributions, gather_edge_indel_counts};
  use crate::optimize::indel::{EdgeIndels, IndelPolicy, IndelTerm, poisson_indel_log_lh};
  use crate::optimize::likelihood::evaluate_partitions_log_lh_only;
  use crate::optimize::params::BranchOptMethod;
  use crate::optimize::params::ExistingBranchLengths;
  use crate::optimize::zero_boundary::{ZeroLength, is_zero_better_than, is_zero_branch_optimal};
  use crate::partition::optimize;
  use crate::partition::optimize::contribution::OptimizationContribution;
  use crate::partition::set::PartitionSet;
  use crate::pretty_assert_neg_inf;
  use crate::seq::indel::InDel;
  use crate::test_utils::{ReconstructionMut, SingleReconstruction, deletion, sparse_reconstruction_mut};
  use eyre::Report;
  use maplit::btreemap;
  use ndarray::array;
  use rstest::rstest;
  use treetime_graph::key_map::EdgeMap;

  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::graph::Graph;
  use treetime_graph::node_names::NodeNames;
  use treetime_utils::pretty_assert_abs_diff_eq;

  use treetime_io::fasta::{FastaRecord, fasta_read};
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;
  use treetime_primitives::Seq;
  use treetime_utils::cast::ToF64Exact;

  #[rstest]
  #[case::missing(">A\nAAA\n>B\nAAA\n>C\nNNN\n>D\nAAA\n", 0)]
  #[case::inserted(">A\n---\n>B\n---\n>C\nAAA\n>D\nGGG\n", 1)]
  fn no_substitution_sites_preserve_length_without_indels(
    #[case] alignment: &str,
    #[case] events: usize,
    #[values(BranchOptMethod::Newton, BranchOptMethod::Brent)] method: BranchOptMethod,
  ) -> Result<(), Report> {
    use crate::optimize::likelihood::evaluate_partitions;
    use crate::test_utils::{find_node_key_by_name, run_dense_marginal_with_newick, run_sparse_marginal_with_newick};

    let tree = "((A:0.3,(B:0.25,C:0.17)BC:0.2)ABC:0.25,D:0.4)root;";
    let parsed = nwk_read(tree.as_bytes())?;
    let graph = &parsed.graph;
    let child = find_node_key_by_name(graph, &parsed.names, "C").unwrap();
    let (_, edge) = graph.node_parent(child)?.unwrap();
    let model = jc69(JC69Params::default())?;
    for partitions in [
      PartitionSet::Dense(vec![run_dense_marginal_with_newick(tree, alignment, &model)?.1]),
      PartitionSet::Sparse(vec![run_sparse_marginal_with_newick(tree, alignment, &model)?.1]),
    ] {
      let mut lengths = parsed.branch_lengths.clone();
      let contributions = gather_edge_contributions(graph, &partitions)?;
      let objective = &contributions[&edge];
      let counts = gather_edge_indel_counts(graph, &partitions)?;
      assert_eq!(events, counts[&edge]);
      let indels = IndelPolicy::Exclude.edge_indels(graph, &partitions, &lengths)?;
      let zero = ZeroLength::of_edge(objective, indels.term(edge));
      assert_eq!(zero, ZeroLength::Admissible);
      assert!(!is_zero_branch_optimal(objective, zero));
      for t in [0.0, 0.17, 1.0] {
        let metrics = evaluate_partitions(objective, t)?;
        assert_eq!(
          (0.0, 0.0, 0.0),
          (metrics.log_lh.value(), metrics.derivative, metrics.second_derivative)
        );
      }
      optimize_edge_lengths(graph, 3, &contributions, &indels, method, &mut lengths, &NoopCancel)?;
      assert_eq!(lengths[&edge], parsed.branch_lengths[&edge]);

      // With the Poisson term the optimum is count / rate, even with no sites.
      let included = EdgeIndels::Included {
        counts,
        alignment_rates: btreemap! {1 => 5.0},
        uncarried: std::collections::BTreeMap::new(),
      };
      optimize_edge_lengths(graph, 3, &contributions, &included, method, &mut lengths, &NoopCancel)?;
      pretty_assert_abs_diff_eq!(lengths[&edge].unwrap(), events.to_f64_exact() / 5.0, epsilon = 1e-5);
    }
    Ok(())
  }

  pub(crate) fn inject_indels_on_first_edge(
    graph: &Graph,
    reconstruction: &mut PartitionSet,
    indels: &[InDel],
  ) -> GraphEdgeKey {
    let first_edge_key = graph.get_edges().collect::<Vec<_>>()[0].key();
    match reconstruction.single_mut() {
      ReconstructionMut::Dense(dense) => {
        dense.edges.estimates.get_mut(first_edge_key).unwrap().indels = indels.to_vec();
      },
      ReconstructionMut::Sparse(sparse) => {
        sparse.partition.obs_edges.get_mut(first_edge_key).unwrap().indels = indels.to_vec();
      },
    }
    first_edge_key
  }

  fn identical_alignment() -> Result<Vec<FastaRecord>, Report> {
    let alphabet = Alphabet::default();
    fasta_read(
      b">A\nACGTACGTACGTACGT\n>B\nACGTACGTACGTACGT\n>C\nACGTACGTACGTACGT\n>D\nACGTACGTACGTACGT\n".as_slice(),
      &alphabet,
    )
  }

  pub(crate) fn setup_identical_reconstruction(
    graph: &Graph,
    names: &NodeNames,
    branch_lengths: &mut EdgeMap<Option<f64>>,
  ) -> Result<PartitionSet, Report> {
    let aln: Vec<AlignmentRecord> = identical_alignment()?.into_iter().map(AlignmentRecord::from).collect();
    setup_reconstruction(graph, names, &aln, branch_lengths)
  }

  #[test]
  fn test_optimize_indel_estimate_rate_no_indels() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let aln = simple_alignment()?;
    let reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let rate = IndelPolicy::Include
      .edge_indels(&graph, &reconstruction, &branch_lengths)?
      .rate();
    pretty_assert_abs_diff_eq!(rate, 0.0, epsilon = 1e-15);
    Ok(())
  }

  #[test]
  fn test_optimize_indel_estimate_rate_with_indels() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let aln = simple_alignment()?;
    let mut reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
    inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);

    let rate = IndelPolicy::Include
      .edge_indels(&graph, &reconstruction, &branch_lengths)?
      .rate();

    let total_bl: f64 = graph
      .get_edges()
      .map(|e| branch_lengths.get(e.key()).copied().flatten().unwrap_or(0.0))
      .sum();
    let expected_rate = 1.0 / total_bl;
    pretty_assert_abs_diff_eq!(rate, expected_rate, epsilon = 1e-10);
    Ok(())
  }

  #[test]
  fn test_optimize_indel_total_log_lh_matches_manual_sum() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let aln = simple_alignment()?;
    let mut reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
    let first_edge_key = inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);
    branch_lengths.insert(first_edge_key, Some(0.1));

    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let indel_rate = indels.rate();
    let total_lh = indels
      .total_log_lh(&graph, &branch_lengths)
      .expect("valid branch lengths")
      .value();

    let expected_total_lh: f64 = graph
      .get_edges()
      .map(|edge_ref| {
        let edge_key = edge_ref.key();
        let branch_length = branch_lengths.get(edge_key).copied().flatten().unwrap_or(0.0);
        let indel_count = if edge_key == first_edge_key { 1 } else { 0 };
        poisson_indel_log_lh(indel_count, indel_rate, branch_length)
          .expect("valid Poisson parameters")
          .log_lh
          .value()
      })
      .sum();

    pretty_assert_abs_diff_eq!(total_lh, expected_total_lh, epsilon = 1e-10);
    Ok(())
  }

  #[test]
  fn test_optimize_indel_total_log_lh_zero_branch_length_with_indels_is_neg_infinity() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let aln = simple_alignment()?;
    let mut reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
    inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);
    branch_lengths.insert(graph.get_edges().collect::<Vec<_>>()[0].key(), Some(0.0));

    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let indel_rate = indels.rate();
    let total_lh = indels
      .total_log_lh(&graph, &branch_lengths)
      .expect("valid branch lengths")
      .value();

    pretty_assert_neg_inf!(total_lh);
    Ok(())
  }

  #[test]
  fn test_optimize_indel_total_log_lh_zero_branch_length_without_indels_is_finite() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let aln = simple_alignment()?;
    let reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    branch_lengths.insert(graph.get_edges().collect::<Vec<_>>()[0].key(), Some(0.0));

    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let indel_rate = indels.rate();
    let total_lh = indels
      .total_log_lh(&graph, &branch_lengths)
      .expect("valid branch lengths")
      .value();

    assert!(total_lh.is_finite(), "Expected finite total indel LH, got {total_lh}");
    Ok(())
  }

  #[test]
  fn test_optimize_indel_optimize_edge_lengths_with_fixed_rate_uses_supplied_indel_rate() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_low_names = nwk_parsed.names.clone();
    let graph_low = nwk_parsed.graph;
    let mut branch_lengths_low = nwk_parsed.branch_lengths;
    let mut reconstruction_low = setup_identical_reconstruction(&graph_low, &graph_low_names, &mut branch_lengths_low)?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let graph_high_names = nwk_parsed.names.clone();
    let graph_high = nwk_parsed.graph;
    let mut branch_lengths_high = nwk_parsed.branch_lengths;
    let mut reconstruction_high =
      setup_identical_reconstruction(&graph_high, &graph_high_names, &mut branch_lengths_high)?;

    let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
    inject_indels_on_first_edge(&graph_low, &mut reconstruction_low, &indels);
    inject_indels_on_first_edge(&graph_high, &mut reconstruction_high, &indels);

    for edge_ref in graph_low.get_edges() {
      branch_lengths_low.insert(edge_ref.key(), Some(0.0));
    }
    for edge_ref in graph_high.get_edges() {
      branch_lengths_high.insert(edge_ref.key(), Some(0.0));
    }

    let total_length_low = reconstruction_low.total_length();
    let contributions_low = gather_edge_contributions(&graph_low, &reconstruction_low)?;
    let indel_counts_low = gather_edge_indel_counts(&graph_low, &reconstruction_low)?;
    optimize_edge_lengths(
      &graph_low,
      total_length_low,
      &contributions_low,
      &EdgeIndels::Included {
        counts: indel_counts_low,
        alignment_rates: btreemap! {1 => 1.0},
        uncarried: std::collections::BTreeMap::new(),
      },
      BranchOptMethod::Newton,
      &mut branch_lengths_low,
      &NoopCancel,
    )?;
    let total_length_high = reconstruction_high.total_length();
    let contributions_high = gather_edge_contributions(&graph_high, &reconstruction_high)?;
    let indel_counts_high = gather_edge_indel_counts(&graph_high, &reconstruction_high)?;
    optimize_edge_lengths(
      &graph_high,
      total_length_high,
      &contributions_high,
      &EdgeIndels::Included {
        counts: indel_counts_high,
        alignment_rates: btreemap! {1 => 8.0},
        uncarried: std::collections::BTreeMap::new(),
      },
      BranchOptMethod::Newton,
      &mut branch_lengths_high,
      &NoopCancel,
    )?;

    let optimized_bl_low = branch_lengths_low[&graph_low.get_edges().collect::<Vec<_>>()[0].key()].unwrap();
    let optimized_bl_high = branch_lengths_high[&graph_high.get_edges().collect::<Vec<_>>()[0].key()].unwrap();

    assert!(
      optimized_bl_low > optimized_bl_high,
      "Expected larger supplied indel rate to shrink the optimized branch length, got low-rate={optimized_bl_low} high-rate={optimized_bl_high}"
    );
    Ok(())
  }

  #[test]
  fn test_optimize_indel_initial_guess_nonzero_with_indels() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut reconstruction = setup_identical_reconstruction(&graph, &names, &mut branch_lengths)?;

    let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
    inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);

    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(
      &graph,
      &indels,
      &evidence,
      ExistingBranchLengths::Overwrite,
      &mut branch_lengths,
    )?;

    let bl = branch_lengths[&graph.get_edges().collect::<Vec<_>>()[0].key()].unwrap();
    assert!(
      bl > 0.0,
      "Branch with indels but no subs should have positive initial guess, got {bl}"
    );
    Ok(())
  }

  #[test]
  fn test_optimize_indel_initial_guess_zero_bl_tree_with_indels() -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut reconstruction = setup_identical_reconstruction(&graph, &names, &mut branch_lengths)?;

    for edge_ref in graph.get_edges() {
      branch_lengths.insert(edge_ref.key(), Some(0.0));
    }

    let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
    inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);

    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(
      &graph,
      &indels,
      &evidence,
      ExistingBranchLengths::Overwrite,
      &mut branch_lengths,
    )?;

    let bl = branch_lengths[&graph.get_edges().collect::<Vec<_>>()[0].key()].unwrap();
    assert!(
      bl > 0.0,
      "Indel-bearing edge on zero-BL tree should get positive initial guess, got {bl}"
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_optimize_indel_run_optimize_nonzero_with_indels(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let aln = simple_alignment()?;
    let mut reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    let indels = vec![
      deletion((0, 3), Seq::try_from_str("ACG")?),
      deletion((5, 8), Seq::try_from_str("ACG")?),
    ];
    inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);

    let total_length = reconstruction.total_length();
    let contributions = gather_edge_contributions(&graph, &reconstruction)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;

    let bl = branch_lengths[&graph.get_edges().collect::<Vec<_>>()[0].key()].unwrap();
    assert!(
      bl > 0.0,
      "Branch with indels should have positive length after optimization, got {bl}"
    );
    assert!(bl.is_finite(), "Optimized branch length should be finite, got {bl}");
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::without_indels(false)]
  #[case::with_indels(   true)]
  #[trace]
  fn test_optimize_indel_run_optimize_rejects_negative_branch_length(#[case] has_indels: bool) -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let aln = simple_alignment()?;
    let mut reconstruction = setup_reconstruction(&graph, &names, &aln, &mut branch_lengths)?;

    branch_lengths.insert(graph.get_edges().collect::<Vec<_>>()[0].key(), Some(-0.1));
    if has_indels {
      let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
      inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);
    }

    let total_length = reconstruction.total_length();
    let contributions = gather_edge_contributions(&graph, &reconstruction)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let error = optimize_edge_lengths(&graph, total_length, &contributions, &indels, BranchOptMethod::Brent, &mut branch_lengths, &NoopCancel)
      .expect_err("negative branch length must return an error");
    let message = format!("{error:?}");
    assert!(message.contains("finite and non-negative"), "Unexpected error: {message}");
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_optimize_indel_zero_bl_pipeline_escapes_zero(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut reconstruction = setup_identical_reconstruction(&graph, &names, &mut branch_lengths)?;

    for edge_ref in graph.get_edges() {
      branch_lengths.insert(edge_ref.key(), Some(0.0));
    }

    let first_edge_key = graph.get_edges().collect::<Vec<_>>()[0].key();
    sparse_reconstruction_mut(&mut reconstruction)
      .partition
      .obs_edges
      .get_mut(first_edge_key)
      .unwrap()
      .indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];

    let total_length = reconstruction.total_length();
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(
      &graph,
      &indels,
      &evidence,
      ExistingBranchLengths::Overwrite,
      &mut branch_lengths,
    )?;

    let bl_after_guess = branch_lengths[&graph.get_edges().collect::<Vec<_>>()[0].key()].unwrap();
    assert!(
      bl_after_guess > 0.0,
      "initial_guess should bootstrap positive BL for indel-bearing edge, got {bl_after_guess}"
    );

    let (reconstruction, _) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let total_length = reconstruction.total_length();
    let contributions = gather_edge_contributions(&graph, &reconstruction)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;

    let bl_final = branch_lengths[&graph.get_edges().collect::<Vec<_>>()[0].key()].unwrap();
    assert!(bl_final > 0.0, "Optimized BL should be positive, got {bl_final}");
    assert!(bl_final.is_finite(), "Optimized BL should be finite, got {bl_final}");
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::k1( 1)]
  #[case::k2( 2)]
  #[case::k3( 3)]
  #[case::k5( 5)]
  #[case::k10(10)]
  #[trace]
  fn test_optimize_indel_poisson_mle_derivative_zero(#[case] k: usize) {
    let mu = 3.0;
    let t_mle = k.to_f64_exact() / mu;
    let metrics = poisson_indel_log_lh(k, mu, t_mle).expect("valid Poisson parameters");
    pretty_assert_abs_diff_eq!(0.0, metrics.derivative, epsilon = 1e-13);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::below_far(  -0.5 )]
  #[case::below_near( -0.1 )]
  #[case::below_close(-0.01)]
  #[case::above_close( 0.01)]
  #[case::above_near(  0.1 )]
  #[case::above_far(   0.5 )]
  #[trace]
  fn test_optimize_indel_poisson_mle_is_maximum(#[case] delta: f64) {
    let k = 4;
    let mu = 2.0;
    let t_mle = k.to_f64_exact() / mu;
    let t = t_mle + delta;
    let lh_mle = poisson_indel_log_lh(k, mu, t_mle).expect("valid Poisson parameters").log_lh.value();
    let lh = poisson_indel_log_lh(k, mu, t).expect("valid Poisson parameters").log_lh.value();
    assert!(lh <= lh_mle + 1e-14, "log-lh at t={t} ({lh}) should be <= log-lh at MLE ({lh_mle})");
  }

  #[test]
  fn test_optimize_indel_zero_branch_no_indels_unchanged() {
    let gtr = jc69(JC69Params::default()).unwrap();
    let coefficients = array![[0.0, 1.0, 0.0, 0.0]];
    let contribution = OptimizationContribution::Dense(optimize::dense::PartitionContribution::new(coefficients, &gtr));

    let contributions = [contribution];
    let zero_length = ZeroLength::of_edge(&contributions, IndelTerm::new(0, 0.0));

    assert!(is_zero_branch_optimal(&contributions, zero_length));
  }

  #[test]
  fn test_optimize_indel_grid_zero_comparison_rejects_zero_with_indels() {
    let gtr = jc69(JC69Params::default()).unwrap();
    let coefficients = array![[1.0, 0.0, 0.0, 0.0]];
    let contribution = OptimizationContribution::Dense(optimize::dense::PartitionContribution::new(coefficients, &gtr));
    let contributions = vec![contribution];

    let best_positive = 0.01;
    let indel_count = 1_usize;
    let indel_rate = 5.0;
    let indels = IndelTerm::new(indel_count, indel_rate);

    let sub_lh_zero = evaluate_partitions_log_lh_only(&contributions, 0.0)
      .expect("valid branch length")
      .value();
    let sub_lh_best = evaluate_partitions_log_lh_only(&contributions, best_positive)
      .expect("valid branch length")
      .value();
    assert!(
      sub_lh_zero > sub_lh_best,
      "Bug precondition: subs-only likelihood at zero ({sub_lh_zero}) should exceed positive ({sub_lh_best})"
    );

    let indel_lh_near_zero = poisson_indel_log_lh(indel_count, indel_rate, 1e-15)
      .expect("valid Poisson parameters")
      .log_lh
      .value();
    let indel_lh_at_best = poisson_indel_log_lh(indel_count, indel_rate, best_positive)
      .expect("valid Poisson parameters")
      .log_lh
      .value();

    let combined_near_zero = sub_lh_zero + indel_lh_near_zero;
    let combined_at_best = sub_lh_best + indel_lh_at_best;

    assert!(
      combined_at_best > combined_near_zero,
      "Indel-aware comparison should prefer positive t: at_best={combined_at_best}, near_zero={combined_near_zero}"
    );

    assert!(
      !is_zero_better_than(
        &contributions,
        indels,
        ZeroLength::of_edge(&contributions, indels),
        best_positive
      )
      .expect("valid branch length"),
      "Production helper must return false when indel_count > 0"
    );
  }

  #[test]
  fn test_optimize_indel_grid_zero_comparison_allows_zero_without_indels() {
    let gtr = jc69(JC69Params::default()).unwrap();
    let coefficients = array![[1.0, 0.0, 0.0, 0.0]];
    let contribution = OptimizationContribution::Dense(optimize::dense::PartitionContribution::new(coefficients, &gtr));
    let contributions = vec![contribution];
    let indels = IndelTerm::new(0, 0.0);

    assert!(
      is_zero_better_than(
        &contributions,
        indels,
        ZeroLength::of_edge(&contributions, indels),
        0.01
      )
      .expect("valid branch length"),
      "Production helper should return true when indel_count == 0 and zero is better for subs"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::k1_mu5( 1, 5.0)]
  #[case::k2_mu5( 2, 5.0)]
  #[case::k3_mu10(3, 10.0)]
  #[case::k5_mu3( 5, 3.0)]
  #[trace]
  fn test_optimize_indel_newton_converges_to_poisson_mle(
    #[case] k: usize,
    #[case] mu: f64,
  ) {
    let t_mle = k.to_f64_exact() / mu;

    let metrics_at_mle = poisson_indel_log_lh(k, mu, t_mle).expect("valid Poisson parameters");
    pretty_assert_abs_diff_eq!(metrics_at_mle.derivative, 0.0, epsilon = 1e-13);
    assert!(metrics_at_mle.second_derivative < 0.0, "Second derivative must be negative at MLE");

    let t_start = t_mle * 1.5;
    let metrics = poisson_indel_log_lh(k, mu, t_start).expect("valid Poisson parameters");
    let newton_step = metrics.derivative / metrics.second_derivative;
    let t_next = t_start - newton_step;

    assert!(
      (t_next - t_mle).abs() < (t_start - t_mle).abs(),
      "Newton step should converge toward MLE: t_next={t_next}, t_mle={t_mle}, t_start={t_start}"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_optimize_indel_min_branch_length_clamping(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;
    let mut reconstruction = setup_identical_reconstruction(&graph, &names, &mut branch_lengths)?;

    let indels = vec![deletion((0, 3), Seq::try_from_str("ACG")?)];
    let _first_edge_key = inject_indels_on_first_edge(&graph, &mut reconstruction, &indels);

    let edge_ref = &graph.get_edges().collect::<Vec<_>>()[0];
    branch_lengths.insert(edge_ref.key(), Some(1e-15));

    let (reconstruction, _) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let total_length = reconstruction.total_length();
    let contributions = gather_edge_contributions(&graph, &reconstruction)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;

    let bl = branch_lengths[&edge_ref.key()].unwrap();

    assert!(
      bl > 0.0,
      "Indel-bearing edge must have positive BL after optimization (min_branch_length clamping), got {bl}"
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::k0(0, 5.0, 0.1)]
  #[case::k1(1, 5.0, 0.1)]
  #[case::k3(3, 5.0, 0.1)]
  #[case::k5(5, 5.0, 0.5)]
  #[trace]
  fn test_optimize_indel_evaluate_with_indels_shifts_log_lh(
    #[case] k: usize,
    #[case] mu: f64,
    #[case] t: f64,
  ) {
    let gtr = jc69(JC69Params::default()).unwrap();
    let coefficients = array![[0.5, 0.3, 0.1, 0.1]];
    let contribution = OptimizationContribution::Dense(optimize::dense::PartitionContribution::new(coefficients, &gtr));
    let contributions = vec![contribution];

    let sub_only = evaluate_partitions_log_lh_only(&contributions, t).expect("valid branch length").value();
    let indel_lh = poisson_indel_log_lh(k, mu, t).expect("valid Poisson parameters").log_lh.value();
    let combined = sub_only + indel_lh;

    if k == 0 {
      assert!(combined < sub_only, "k=0 indel term should reduce log-lh: combined={combined} < sub_only={sub_only}");
    } else {
      assert!(
        (combined - sub_only).abs() > 1e-10,
        "k={k} indel term should shift log-lh: combined={combined}, sub_only={sub_only}"
      );
    }
  }

  mod generators {
    use proptest::prelude::*;

    pub(super) fn poisson_params() -> impl Strategy<Value = (usize, f64, f64)> {
      (1..200_usize, 0.1..1000.0_f64, 1e-8..100.0_f64)
    }
  }

  mod prop_tests {
    use super::generators;
    use crate::optimize::indel::poisson_indel_log_lh;
    use proptest::prelude::*;
    use treetime_utils::cast::ToF64Exact;
    use treetime_utils::prop_assert_abs_diff_eq;

    proptest! {
      #[test]
      fn test_prop_optimize_indel_concavity((k, mu, t) in generators::poisson_params()) {
        let metrics = poisson_indel_log_lh(k, mu, t).expect("valid Poisson parameters");
        prop_assert!(
          metrics.second_derivative < 0.0,
          "Expected negative second derivative for k={k}, mu={mu}, t={t}, got {}",
          metrics.second_derivative
        );
      }

      #[test]
      fn test_prop_optimize_indel_mle_derivative((k, mu, _t) in generators::poisson_params()) {
        let t_mle = k.to_f64_exact() / mu;
        let metrics = poisson_indel_log_lh(k, mu, t_mle).expect("valid Poisson parameters");
        prop_assert_abs_diff_eq!(metrics.derivative, 0.0, epsilon = 1e-10);
      }

      #[test]
      fn test_prop_optimize_indel_derivative_positive_near_zero((k, mu, _t) in generators::poisson_params()) {
        let near_zero = 1e-10;
        let metrics = poisson_indel_log_lh(k, mu, near_zero).expect("valid Poisson parameters");
        prop_assert!(
          metrics.derivative > 0.0,
          "Poisson derivative near t=0 should be positive for k={k}, mu={mu}, got {}",
          metrics.derivative
        );
      }
    }
  }
}
