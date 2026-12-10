#[cfg(test)]
pub(super) mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::optimize::dispatch::{guess_initial_branch_lengths, optimize_edge_lengths};
  use crate::optimize::gather::{InitialGuessEvidence, gather_edge_contributions};
  use crate::optimize::indel::{EdgeIndels, IndelPolicy};
  use crate::optimize::iteration::apply_damping;
  use crate::optimize::params::ExistingBranchLengths;
  use crate::optimize::params::OptimizeLoopSettings;
  use crate::optimize::params::{BranchOptMethod, TopologyOps};
  use crate::optimize::partition_rates::PartitionRates;
  use crate::optimize::run_loop::{find_zero_optimal_internal_edges, prune_and_merge_in_loop, run_optimize_loop};
  use crate::optimize::topology::merge_shared_mutations::MergeLedger;
  use crate::optimize::topology::merge_shared_mutations::merge_shared_mutation_branches;
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::partition::marginal::dense::partition::PartitionMarginalDense;
  use crate::partition::marginal::reconstruction::{DenseReconstruction, SparseReconstruction};
  use crate::partition::marginal::shared::update::MarginalEdges;
  use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
  use crate::partition::set::PartitionSet;
  use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeObs, SparseNodeState};
  use crate::progress::NoopProgress;
  use crate::seq::mutation::Sub;
  use crate::test_utils::leaf_seq_inputs;
  use crate::test_utils::{find_edge_key, find_node_key_by_name};
  use eyre::Report;
  use helpers::{empty_sparse_recon, populate_test_nodes};
  use indoc::indoc;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::scope::Inheritance;

  use pretty_assertions::assert_eq;
  use rstest::rstest;

  use treetime_graph::graph::Graph;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;
  use treetime_primitives::AsciiChar;
  use treetime_primitives::seq;

  #[test]
  fn test_optimize_find_zero_optimal_internal_edges_empty_graph() -> Result<(), Report> {
    let graph = Graph::new();
    let edges = find_zero_optimal_internal_edges(&graph, &EdgeIndels::Excluded, &EdgeMap::new());
    assert_eq!(0, edges.len());
    Ok(())
  }

  #[test]
  fn test_optimize_find_zero_optimal_internal_edges_no_zero_edges() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)I:0.3)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let indels = EdgeIndels::Excluded;
    let edges = find_zero_optimal_internal_edges(&graph, &indels, &branch_lengths);
    assert_eq!(0, edges.len());
    Ok(())
  }

  #[test]
  fn test_optimize_find_zero_optimal_internal_edges_skips_leaves() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.0,B:0.2)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let indels = EdgeIndels::Excluded;
    let edges = find_zero_optimal_internal_edges(&graph, &indels, &branch_lengths);
    assert_eq!(0, edges.len());
    Ok(())
  }

  #[test]
  fn test_optimize_find_zero_optimal_internal_edges_collects_internal() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)I:0.0,C:0.3)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let indels = EdgeIndels::Excluded;
    let edges = find_zero_optimal_internal_edges(&graph, &indels, &branch_lengths);
    assert_eq!(1, edges.len());
    let edge_key = edges[0];
    let edge = graph.get_edge(edge_key).unwrap();
    let target = edge.target();
    let target_name = graph.get_node(target).map(|n| names[n.key()].to_owned());
    assert_eq!(target_name.as_deref(), Some("I"));
    Ok(())
  }

  #[test]
  fn test_optimize_find_zero_optimal_internal_edges_skips_indel_edges_only_when_indels_are_included()
  -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)I:0.0,C:0.3)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let indel_edge = find_edge_key(&graph, &names, "root", "I").unwrap();
    let included = EdgeIndels::Included {
      counts: graph
        .get_edges()
        .map(|edge| (edge.key(), usize::from(edge.key() == indel_edge)))
        .collect(),
      alignment_rates: [(0, 1.0)].into(),
      uncarried: std::collections::BTreeMap::new(),
    };

    let with_indels = find_zero_optimal_internal_edges(&graph, &included, &branch_lengths);
    let without_indels = find_zero_optimal_internal_edges(&graph, &EdgeIndels::Excluded, &branch_lengths);

    assert_eq!(with_indels, vec![]);
    assert_eq!(without_indels, vec![indel_edge]);
    Ok(())
  }

  #[test]
  fn test_optimize_find_zero_optimal_internal_edges_multiple() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(((A:0.1,B:0.1)I1:0.0,C:0.1)I2:0.0,D:0.1)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let indels = EdgeIndels::Excluded;
    let edges = find_zero_optimal_internal_edges(&graph, &indels, &branch_lengths);
    assert_eq!(2, edges.len());
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_optimize_loop_with_topology_cleanup_sparse(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let nuc = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
        >A
        ACGTACGTACGT
        >B
        ACGTACGTACGT
        >C
        ACGTACGTACGG
        >D
        TCGTACGTACGT
      "#}.as_bytes(),
      &nuc,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.01,B:0.01)AB:0.01,(C:0.01,D:0.01)CD:0.01)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;

    let fitch = create_fitch_partition(&graph, nuc, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (sp_partition, sp_node_states) = fitch.into_marginal_sparse(&graph)?;
    let reconstruction = PartitionSet::Sparse(vec![SparseReconstruction::seeded(sp_partition, jc69(JC69Params::default())?, sp_node_states)]);
    let (mut reconstruction, _) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;

    let total_length = reconstruction.total_length();
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(&graph, &indels, &evidence, ExistingBranchLengths::Overwrite, &mut branch_lengths)?;

    let initial_node_count = graph.get_nodes().count();

    let mut lh_prev = f64::MIN;
    for i in 0..10 {
      let sparse_lh;
      (reconstruction, sparse_lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
      let sparse_lh = sparse_lh.value();
      let total_lh = sparse_lh;

      if (total_lh - lh_prev).abs() < 1e-2 {
        break;
      }

      let old_branch_lengths = branch_lengths.clone();
      let total_length = reconstruction.total_length();
      let contributions = gather_edge_contributions(&graph, &reconstruction)?;
      let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
      optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;
        let zero_optimal_edges = find_zero_optimal_internal_edges(&graph, &indels, &branch_lengths);
      apply_damping(&mut branch_lengths, &old_branch_lengths, 0.75, i);
      let mut names_tt_11 = names.clone();
      let cleanup = prune_and_merge_in_loop(&mut graph, reconstruction, &zero_optimal_edges, TopologyOps::default(), &mut branch_lengths, &mut names_tt_11, &mut MergeLedger::new(IndelPolicy::Include))?;
      reconstruction = cleanup.partitions;

      lh_prev = total_lh;
    }

    let final_node_count = graph.get_nodes().count();
    assert!(
      final_node_count < initial_node_count,
      "Expected topology simplification: {initial_node_count} nodes -> {final_node_count} nodes"
    );

    for edge in graph.get_edges() {
      let bl = branch_lengths.get(edge.key()).copied().flatten().unwrap_or(0.0);
      assert!(bl >= 0.0, "Negative branch length after optimization: {bl}");
    }

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_optimize_loop_no_collapse_when_branches_nonzero(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let nuc = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
        >A
        ACGTACGTACGT
        >B
        TCGTACGTACGT
        >C
        ACGTACGTACCA
        >D
        ACGTACGTAAGA
      "#}.as_bytes(),
      &nuc,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)AB:0.05,C:0.1,D:0.1)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;


    let fitch = create_fitch_partition(&graph, nuc, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (sp_partition, sp_node_states) = fitch.into_marginal_sparse(&graph)?;
    let reconstruction = PartitionSet::Sparse(vec![SparseReconstruction::seeded(sp_partition, jc69(JC69Params::default())?, sp_node_states)]);
    let (mut reconstruction, _) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;

    let total_length = reconstruction.total_length();
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(&graph, &indels, &evidence, ExistingBranchLengths::Overwrite, &mut branch_lengths)?;

    let initial_node_count = graph.get_nodes().count();

    let mut lh_prev = f64::MIN;
    for i in 0..10 {
      let total_lh;
      (reconstruction, total_lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
      let total_lh = total_lh.value();
      if (total_lh - lh_prev).abs() < 1e-2 {
        break;
      }

      let old_branch_lengths = branch_lengths.clone();
      let total_length = reconstruction.total_length();
      let contributions = gather_edge_contributions(&graph, &reconstruction)?;
      let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
      optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;
        let zero_optimal_edges = find_zero_optimal_internal_edges(&graph, &indels, &branch_lengths);
      apply_damping(&mut branch_lengths, &old_branch_lengths, 0.75, i);
      let mut names_tt_10 = names.clone();
      let cleanup = prune_and_merge_in_loop(&mut graph, reconstruction, &zero_optimal_edges, TopologyOps::default(), &mut branch_lengths, &mut names_tt_10, &mut MergeLedger::new(IndelPolicy::Include))?;
      reconstruction = cleanup.partitions;

      lh_prev = total_lh;
    }

    assert_eq!(graph.get_nodes().count(), initial_node_count);

    Ok(())
  }

  #[test]
  fn test_optimize_merge_then_marginal_finite_likelihood() -> Result<(), Report> {
    let nuc = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
        >A
        TCGTACGTACGTACGT
        >B
        TCGTACGTACGTACGT
        >C
        ACGTACGTACGTACGT
        >D
        ACGTACGTACGTACGT
        >E
        ACGTACGTACGTACGT
      "#}
      .as_bytes(),
      &nuc,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"(A:0.001,B:0.001,C:0.001,D:0.001,E:0.001)root:0.0;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;

    let fitch = create_fitch_partition(&graph, nuc, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (sp_partition, sp_node_states) = fitch.into_marginal_sparse(&graph)?;
    let sparse = SparseReconstruction::seeded(sp_partition, jc69(JC69Params::default())?, sp_node_states);
    let (sparse, _) = sparse.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;

    let initial_node_count = graph.get_nodes().count();

    let mut sparse_obs = [sparse];
    let merged = merge_shared_mutation_branches(&mut graph, &mut names, &mut sparse_obs, &mut branch_lengths)?;
    assert!(merged > 0, "A and B should share mutation A->T, triggering merge");
    graph.build()?;

    assert!(
      graph.get_nodes().count() > initial_node_count,
      "merge should have created new internal nodes"
    );

    let [sparse] = sparse_obs;
    let reconstruction = PartitionSet::Sparse(vec![sparse.reconcile_node_states(&graph)]);

    let (_, lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let lh = lh.value();
    assert!(lh.is_finite(), "log-likelihood must be finite after merge: {lh}");
    assert!(lh < 0.0, "log-likelihood must be negative: {lh}");

    Ok(())
  }

  #[test]
  fn test_optimize_cascading_collapse_parent_child_both_zero() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(((A:0.1,B:0.1)I2:0.0)I1:0.0,C:0.1)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;

    let ri1_key = find_edge_key(&graph, &names, "root", "I1").unwrap();
    let i1i2_key = find_edge_key(&graph, &names, "I1", "I2").unwrap();

    let mut partition = empty_sparse_recon()?;
    populate_test_nodes(&mut partition, &graph);
    for edge in graph.get_edges() {
      partition
        .partition
        .obs_edges
        .insert(edge.key(), SparseEdgeObs::default());
    }
    let reconstruction = PartitionSet::Sparse(vec![partition]);

    let mut names_tt_8 = names.clone();
    let cleanup = prune_and_merge_in_loop(
      &mut graph,
      reconstruction,
      &[ri1_key, i1i2_key],
      TopologyOps::default(),
      &mut branch_lengths,
      &mut names_tt_8,
      &mut MergeLedger::new(IndelPolicy::Include),
    )?;
    let changed = cleanup.topology_changed;
    assert!(changed);

    assert!(find_node_key_by_name(&graph, &names, "I1").is_none());
    assert!(find_node_key_by_name(&graph, &names, "I2").is_none());

    let root_key = find_node_key_by_name(&graph, &names, "root").unwrap();
    let root_node = graph.get_node(root_key).unwrap();
    assert_eq!(3, root_node.degree_out());

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::newton(BranchOptMethod::Newton)]
  #[case::brent( BranchOptMethod::Brent)]
  #[trace]
  fn test_optimize_loop_with_topology_cleanup_dense(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let nuc = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
        >A
        ACGTACGTACGT
        >B
        ACGTACGTACGT
        >C
        ACGTACGTACGG
        >D
        TCGTACGTACGT
      "#}.as_bytes(),
      &nuc,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.01,B:0.01)AB:0.01,(C:0.01,D:0.01)CD:0.01)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;


    let dense_partition = PartitionMarginalDense::new(nuc, &graph, &leaf_seq_inputs(&graph, &names, aln))?;
    let reconstruction = PartitionSet::Dense(vec![DenseReconstruction::seeded(dense_partition, jc69(JC69Params::default())?)]);

    let (mut reconstruction, _) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;

    let total_length = reconstruction.total_length();
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(&graph, &indels, &evidence, ExistingBranchLengths::Overwrite, &mut branch_lengths)?;

    let initial_node_count = graph.get_nodes().count();

    let mut lh_prev = f64::MIN;
    for i in 0..10 {
      let dense_lh;
      (reconstruction, dense_lh) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
      let dense_lh = dense_lh.value();
      if (dense_lh - lh_prev).abs() < 1e-2 {
        break;
      }

      let old_branch_lengths = branch_lengths.clone();
      let total_length = reconstruction.total_length();
      let contributions = gather_edge_contributions(&graph, &reconstruction)?;
      let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
      optimize_edge_lengths(&graph, total_length, &contributions, &indels, method, &mut branch_lengths, &NoopCancel)?;
        let zero_optimal_edges = find_zero_optimal_internal_edges(&graph, &indels, &branch_lengths);
      apply_damping(&mut branch_lengths, &old_branch_lengths, 0.75, i);
      let mut names_tt_7 = names.clone();
      let cleanup = prune_and_merge_in_loop(&mut graph, reconstruction, &zero_optimal_edges, TopologyOps::default(), &mut branch_lengths, &mut names_tt_7, &mut MergeLedger::new(IndelPolicy::Include))?;
      reconstruction = cleanup.partitions;

      lh_prev = dense_lh;
    }

    let final_node_count = graph.get_nodes().count();
    assert!(
      final_node_count < initial_node_count,
      "Expected topology simplification: {initial_node_count} nodes -> {final_node_count} nodes"
    );

    for edge in graph.get_edges() {
      let bl = branch_lengths.get(edge.key()).copied().flatten().unwrap_or(0.0);
      assert!(bl >= 0.0, "Negative branch length after optimization: {bl}");
    }

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::brent( BranchOptMethod::Brent)]
  #[case::newton(BranchOptMethod::Newton)]
  #[trace]
  fn test_run_optimize_loop_collapse_disabled_keeps_zero_edge(#[case] method: BranchOptMethod) -> Result<(), Report> {
    let nuc = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
        >A
        ACGTACGTACGT
        >B
        ACGTACGTACGT
        >C
        ACGTACGTACGG
        >D
        TCGTACGTACGT
      "#}.as_bytes(),
      &nuc,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.01,B:0.01)AB:0.01,(C:0.01,D:0.01)CD:0.01)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;


    let fitch = create_fitch_partition(&graph, nuc, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (sp_partition, sp_node_states) = fitch.into_marginal_sparse(&graph)?;
    let reconstruction = PartitionSet::Sparse(vec![SparseReconstruction::seeded(sp_partition, jc69(JC69Params::default())?, sp_node_states)]);
    let (reconstruction, _) = reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(&graph, &indels, &evidence, ExistingBranchLengths::Overwrite, &mut branch_lengths)?;

    let initial_node_count = graph.get_nodes().count();

    let ops = TopologyOps {
      collapse_short_branches: false,
      ..TopologyOps::default()
    };
    let names_tt_2 = names;
    run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 10,
        dp: 1e-2,
        damping: 0.75,
        opt_method: method,
        indel_policy: IndelPolicy::Include,
        topology_ops: ops,
        partition_rates: PartitionRates::Estimate,
      },
      branch_lengths,
      names_tt_2,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert_eq!(
      graph.get_nodes().count(),
      initial_node_count,
      "no collapse when collapse_short_branches is disabled"
    );

    Ok(())
  }

  #[test]
  fn test_run_optimize_loop_topology_change_map_matches_edge_set() -> Result<(), Report> {
    let nuc = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
        >A
        ACGTACGTACGT
        >B
        ACGTACGTACGT
        >C
        ACGTACGTACGG
        >D
        TCGTACGTACGT
      "#}
      .as_bytes(),
      &nuc,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.01,B:0.01)AB:0.01,(C:0.01,D:0.01)CD:0.01)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;

    let fitch = create_fitch_partition(&graph, nuc, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (sp_partition, sp_node_states) = fitch.into_marginal_sparse(&graph)?;
    let reconstruction = PartitionSet::Sparse(vec![SparseReconstruction::seeded(
      sp_partition,
      jc69(JC69Params::default())?,
      sp_node_states,
    )]);
    let (reconstruction, _) =
      reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(
      &graph,
      &indels,
      &evidence,
      ExistingBranchLengths::Overwrite,
      &mut branch_lengths,
    )?;

    let initial_node_count = graph.get_nodes().count();

    let names_tt_1 = names;
    let result = run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 10,
        dp: 1e-2,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
      },
      branch_lengths,
      names_tt_1,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert!(
      graph.get_nodes().count() < initial_node_count,
      "expected a collapse (topology change) with collapse enabled"
    );

    let map_keys: Vec<_> = result.branch_lengths.keys().collect();
    let mut edge_keys: Vec<_> = graph.get_edges().map(|edge| edge.key()).collect();
    edge_keys.sort_unstable();
    assert_eq!(map_keys, edge_keys);

    for bl in result.branch_lengths.values().flatten() {
      assert!(
        bl.is_finite() && *bl >= 0.0,
        "branch length must be finite and non-negative: {bl}"
      );
    }
    Ok(())
  }

  #[test]
  fn test_run_optimize_loop_collapses_a_zero_length_edge_that_carries_a_fitch_substitution() -> Result<(), Report> {
    let nuc = Alphabet::new(AlphabetName::Nuc)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
        >A
        ACGTACGTACGT
        >B
        TCGTACGTACGT
        >C
        ACGTACGTACGG
        >D
        ACGTACGTACGA
      "#}
      .as_bytes(),
      &nuc,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.1,B:0.1)AB:0.05,(C:0.1,D:0.1)CD:0.05)root:0.0;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let mut branch_lengths = nwk_parsed.branch_lengths;

    let fitch = create_fitch_partition(&graph, nuc, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (sp_partition, sp_node_states) = fitch.into_marginal_sparse(&graph)?;
    let reconstruction = PartitionSet::Sparse(vec![SparseReconstruction::seeded(
      sp_partition,
      jc69(JC69Params::default())?,
      sp_node_states,
    )]);
    let (reconstruction, _) =
      reconstruction.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    let indels = IndelPolicy::Include.edge_indels(&graph, &reconstruction, &branch_lengths)?;
    let evidence = InitialGuessEvidence::gather(&graph, &reconstruction)?;
    guess_initial_branch_lengths(
      &graph,
      &indels,
      &evidence,
      ExistingBranchLengths::Overwrite,
      &mut branch_lengths,
    )?;
    let initial_node_count = graph.get_nodes().count();

    run_optimize_loop(
      &mut graph,
      reconstruction,
      &OptimizeLoopSettings {
        max_iter: 10,
        dp: 1e-2,
        damping: 0.75,
        opt_method: BranchOptMethod::Brent,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
      },
      branch_lengths,
      names,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert_eq!(graph.get_nodes().count(), initial_node_count - 1);
    Ok(())
  }

  pub(crate) mod helpers {
    use super::*;
    use treetime_graph::keymap;

    fn c(b: u8) -> AsciiChar {
      AsciiChar::from_byte_unchecked(b)
    }

    pub(crate) fn sub(reff: u8, pos: usize, qry: u8) -> Sub {
      Sub::new(c(reff), pos, c(qry)).unwrap()
    }

    pub(crate) fn empty_sparse_recon() -> Result<SparseReconstruction, Report> {
      Ok(SparseReconstruction {
        partition: PartitionMarginalSparse {
          alphabet: Alphabet::new(AlphabetName::Nuc)?,
          length: 100,
          total_length: 100,
          root_sequence: seq![],
          obs_nodes: keymap! {},
          obs_edges: keymap! {},
          impute_missing_data: false,
          track_site_scales: false,
          inheritance: Inheritance::ALL,
        },
        model: jc69(JC69Params::default())?.into(),
        node_states: keymap! {},
        edges: MarginalEdges::default(),
        mixture: None,
        layout: None,
      })
    }

    pub(crate) fn populate_test_nodes(recon: &mut SparseReconstruction, graph: &Graph) {
      let ref_seq: treetime_primitives::Seq = std::iter::repeat_with(|| c(b'A'))
        .take(recon.partition.length)
        .collect();
      if recon.partition.root_sequence.is_empty() {
        recon.partition.root_sequence = ref_seq.clone();
      }
      let alphabet = recon.partition.alphabet.clone();
      for node in graph.get_nodes() {
        let key = node.key();
        recon
          .partition
          .obs_nodes
          .entry(key)
          .or_insert_with(|| SparseNodeObs::empty(&alphabet));
        recon
          .node_states
          .entry(key)
          .or_insert_with(|| SparseNodeState::leaf(&ref_seq));
      }
    }
  }
}
