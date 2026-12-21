#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::clock::clock_regression::ClockFit;
  use crate::clock::date_constraints::DateConstraints;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::o;
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
  use crate::partition::marginal::sparse::reroot::reroot_sparse;
  use crate::partition::set::PartitionSet;
  use crate::partition::storage::sparse::{SparseNodeObs, SparseNodeState};
  use crate::progress::NoopProgress;
  use crate::reroot::params::RerootParams;
  use crate::reroot::params::RerootSpec;
  use crate::seq::mutation::Sub;
  use crate::test_utils::leaf_seq_inputs;
  use crate::test_utils::{
    deletion, find_node_key_by_name, fitch_edge_obs, half_residual_sum_of_squares, sparse_edge_obs,
  };
  use crate::timetree::branch_model::BranchModel;
  use crate::timetree::optimization::reroot::{RerootFitParams, RerootedTree, reroot_tree};
  use eyre::Report;
  use indoc::indoc;
  use maplit::btreemap;
  use pretty_assertions::assert_eq;
  use std::collections::BTreeSet;
  use std::sync::Arc;
  use treetime_distribution::Distribution;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::NodeMap;
  use treetime_graph::keymap;
  use treetime_graph::node_names::NodeNames;
  use treetime_graph::scope::Inheritance;

  use treetime_graph::reroot::RerootResult;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{AlignmentRecord, AsciiChar, Seq, seq};
  use treetime_utils::least_squares::LineFit;
  use treetime_utils::make_report;
  use treetime_utils::pretty_assert_abs_diff_eq;

  fn c(b: u8) -> AsciiChar {
    AsciiChar::from_byte_unchecked(b)
  }

  const TREE_NEWICK: &str = "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;";

  fn date_constraints(names: &NodeNames, graph: &Graph) -> DateConstraints {
    let dates = btreemap! {
      o!("A") => 2013.0,
      o!("B") => 2022.0,
      o!("C") => 2017.0,
      o!("D") => 2005.0,
    };

    let mut date_constraints = NodeMap::new();
    for n in graph.get_leaves() {
      let date = dates[&names[n.key()]];
      date_constraints.insert(n.key(), Some(Arc::new(Distribution::point(date, 1.0))));
    }
    DateConstraints {
      by_node: date_constraints,
    }
  }

  fn gap_free_alignment() -> Result<Vec<AlignmentRecord>, Report> {
    let alphabet = Alphabet::default();
    Ok(
      fasta_read(
        indoc! {r#"
        >A
        ACGTACGTACGTACGT
        >B
        ACGTACGTACGTACGA
        >C
        ACGTACGTACGTACGG
        >D
        ACGTACGTACGTACGC
      "#}
        .as_bytes(),
        &alphabet,
      )?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect(),
    )
  }

  #[test]
  fn test_reroot_tree_sparse_with_edge_split() -> Result<(), Report> {
    let aln = gap_free_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let mut names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let constraints = date_constraints(&names, &graph);

    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params {
      alphabet: AlphabetName::Nuc,
      ..JC69Params::default()
    })?;

    let fitch = create_fitch_partition(&graph, alphabet, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (partition, node_states) = fitch.into_marginal_sparse(&graph)?;
    let sparse_partition = PartitionSet::Sparse(vec![SparseReconstruction::seeded(partition, gtr, node_states)]);
    let branch_model = BranchModel::Marginal(sparse_partition);

    let initial_leaf_count = graph.get_leaves().count();
    let initial_node_count = graph.get_nodes().count();

    let RerootedTree {
      graph,
      fit: fit_clock_model,
      ..
    } = reroot_tree(
      graph,
      branch_lengths,
      branch_model,
      &constraints,
      &RerootFitParams {
        outliers: &BTreeSet::new(),
        clock_rate: None,
        reroot_params: Some(&RerootParams::new(RerootSpec::default(), true)),
      },
      &mut names,
      &NoopCancel,
      &NoopProgress,
    )?;
    let ClockFit { model: clock_model, .. } = fit_clock_model.into_clock_fit()?;

    let root = graph.get_exactly_one_root()?;

    assert!(root.inbound().is_empty(), "Root should have no inbound edges");

    assert_eq!(
      graph.get_leaves().count(),
      initial_leaf_count,
      "Leaf count should be unchanged"
    );

    assert!(
      graph.get_nodes().count() >= initial_node_count,
      "Node count should not decrease after reroot"
    );

    let r_squared = clock_model.r_squared().expect("Clock model should have r_squared");
    assert!(r_squared > 0.5, "R² should be > 0.5 for this tree, got {r_squared}");

    let chisq = clock_model.chisq().expect("Clock model should have chisq");
    let dates = [2013.0, 2022.0, 2017.0, 2005.0];
    let shift = 0.05 * 6.18 / 45.0;
    let divs_after_split = [0.2 + shift, 0.3 + shift, 0.25 - shift, 0.17 - shift];
    pretty_assert_abs_diff_eq!(
      half_residual_sum_of_squares(&dates, &divs_after_split),
      chisq,
      epsilon = 1e-12
    );
    pretty_assert_abs_diff_eq!(
      LineFit::least_squares(&dates, &divs_after_split).slope,
      clock_model.clock_rate(),
      epsilon = 1e-12
    );

    Ok(())
  }

  #[test]
  fn test_sparse_reroot_inverts_subs_and_indels_on_path() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.1,B:0.2)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;

    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params::default())?;

    let root_key = find_node_key_by_name(&graph, &names, "root").ok_or_else(|| make_report!("root not found"))?;
    let a_key = find_node_key_by_name(&graph, &names, "A").ok_or_else(|| make_report!("A not found"))?;
    let b_key = find_node_key_by_name(&graph, &names, "B").ok_or_else(|| make_report!("B not found"))?;

    let edge_to_a_key = graph
      .get_edges()
      .find(|e| {
        let src = e.source();
        let tgt = e.target();
        (src == root_key && tgt == a_key) || (src == a_key && tgt == root_key)
      })
      .map(|e| e.key())
      .ok_or_else(|| make_report!("Edge to A not found"))?;

    let sub_original = Sub::new(c(b'A'), 5_usize, c(b'G'))?;
    let indel_original = deletion(
      (10, 12),
      seq![
        AsciiChar::from_byte_unchecked(b'A'),
        AsciiChar::from_byte_unchecked(b'C')
      ],
    );

    let partition = PartitionMarginalSparse {
      alphabet: alphabet.clone(),
      length: 16,
      total_length: 16,
      root_sequence: seq![AsciiChar::from_byte_unchecked(b'A'); 16],
      obs_nodes: keymap! {
        root_key => SparseNodeObs::new(&seq![AsciiChar::from_byte_unchecked(b'A'); 16], &alphabet),
        a_key => SparseNodeObs::new(&seq![AsciiChar::from_byte_unchecked(b'A'); 16], &alphabet),
        b_key => SparseNodeObs::new(&seq![AsciiChar::from_byte_unchecked(b'A'); 16], &alphabet),
      },
      obs_edges: keymap! {
        edge_to_a_key => sparse_edge_obs(vec![sub_original], vec![indel_original]),
      },
      impute_missing_data: false,
      inheritance: Inheritance::ALL,
    };
    let node_states = keymap! {
      root_key => SparseNodeState::leaf(&seq![AsciiChar::from_byte_unchecked(b'A'); 16]),
      a_key => SparseNodeState::leaf(&seq![AsciiChar::from_byte_unchecked(b'A'); 16]),
    };

    let changes = RerootResult {
      inverted_edge_keys: vec![edge_to_a_key],
      ..RerootResult::unchanged(a_key)
    };

    let recon = reroot_sparse(
      vec![SparseReconstruction::seeded(partition, gtr, node_states)],
      &graph,
      &changes,
    )?
    .remove(0);

    let edge_data = &recon.partition.obs_edges[&edge_to_a_key];
    let sub_after = &edge_data.fitch_subs()[0];
    assert_eq!(sub_after.reff(), c(b'G'), "Sub ref should be swapped to G");
    assert_eq!(sub_after.qry(), c(b'A'), "Sub qry should be swapped to A");

    let indel_after = &edge_data.indels[0];
    assert!(!indel_after.is_deletion(), "Indel direction should be toggled");

    assert!(
      recon.edges.backward.is_empty() && recon.edges.forward.is_empty() && recon.edges.estimates.is_empty(),
      "a reroot carries no per-edge results across"
    );

    Ok(())
  }

  #[test]
  fn test_sparse_reroot_inverts_edge_mutations() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.1,B:0.2)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;

    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params::default())?;

    let root_key = find_node_key_by_name(&graph, &names, "root").ok_or_else(|| make_report!("root not found"))?;
    let a_key = find_node_key_by_name(&graph, &names, "A").ok_or_else(|| make_report!("A not found"))?;
    let b_key = find_node_key_by_name(&graph, &names, "B").ok_or_else(|| make_report!("B not found"))?;

    let edge_to_a_key = graph
      .get_edges()
      .find(|e| {
        let src = e.source();
        let tgt = e.target();
        (src == root_key && tgt == a_key) || (src == a_key && tgt == root_key)
      })
      .map(|e| e.key())
      .ok_or_else(|| make_report!("Edge to A not found"))?;

    let root_seq = Seq::try_from_slice(b"ACGTACGT")?;

    let sub = Sub::new(c(b'G'), 2_usize, c(b'T'))?;

    let partition = PartitionMarginalSparse {
      alphabet: alphabet.clone(),
      length: 8,
      total_length: 8,
      root_sequence: root_seq.clone(),
      obs_nodes: keymap! {
        root_key => SparseNodeObs::new(&root_seq, &alphabet),
        a_key => SparseNodeObs::new(&seq![AsciiChar::from_byte_unchecked(b'A'); 8], &alphabet),
        b_key => SparseNodeObs::new(&seq![AsciiChar::from_byte_unchecked(b'A'); 8], &alphabet),
      },
      obs_edges: keymap! {
        edge_to_a_key => fitch_edge_obs(vec![sub]),
      },
      impute_missing_data: false,
      inheritance: Inheritance::ALL,
    };
    let node_states = keymap! {
      root_key => SparseNodeState::leaf(&root_seq),
      a_key => SparseNodeState::leaf(&seq![AsciiChar::from_byte_unchecked(b'A'); 8]),
    };

    let changes = RerootResult {
      inverted_edge_keys: vec![edge_to_a_key],
      ..RerootResult::unchanged(a_key)
    };

    let recon = reroot_sparse(
      vec![SparseReconstruction::seeded(partition, gtr, node_states)],
      &graph,
      &changes,
    )?
    .remove(0);

    let edge_data = &recon.partition.obs_edges[&edge_to_a_key];
    assert_eq!(edge_data.fitch_subs().len(), 1);
    let inverted_sub = &edge_data.fitch_subs()[0];
    assert_eq!(
      inverted_sub.reff(),
      AsciiChar::from_byte_unchecked(b'T'),
      "After inversion, reff should be T (was qry)"
    );
    assert_eq!(
      inverted_sub.qry(),
      AsciiChar::from_byte_unchecked(b'G'),
      "After inversion, qry should be G (was reff)"
    );
    assert_eq!(inverted_sub.pos(), 2, "Position should remain unchanged");

    let expected_new_root_seq = {
      let mut s = root_seq;
      s[2] = c(b'T');
      s
    };
    assert_eq!(
      recon.partition.root_sequence, expected_new_root_seq,
      "root_sequence should reflect the new root's state after edge inversion"
    );

    Ok(())
  }

  #[test]
  fn test_reroot_root_sequence_updated_with_indel() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.1,B:0.2)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params::default())?;

    let root_key = find_node_key_by_name(&graph, &names, "root").ok_or_else(|| make_report!("root not found"))?;
    let a_key = find_node_key_by_name(&graph, &names, "A").ok_or_else(|| make_report!("A not found"))?;
    let b_key = find_node_key_by_name(&graph, &names, "B").ok_or_else(|| make_report!("B not found"))?;
    let edge_to_a_key = graph
      .get_edges()
      .find(|e| e.source() == root_key && e.target() == a_key)
      .map(|e| e.key())
      .ok_or_else(|| make_report!("Edge to A not found"))?;

    let root_seq = Seq::try_from_slice(b"ACGTACGT")?;
    let indel = deletion((2, 4), seq![c(b'G'), c(b'T')]);

    let partition = PartitionMarginalSparse {
      alphabet: alphabet.clone(),
      length: 8,
      total_length: 8,
      root_sequence: root_seq.clone(),
      obs_nodes: keymap! {
        root_key => SparseNodeObs::new(&root_seq, &alphabet),
        a_key => SparseNodeObs::new(&seq![c(b'A'); 8], &alphabet),
        b_key => SparseNodeObs::new(&seq![c(b'A'); 8], &alphabet),
      },
      obs_edges: keymap! {
        edge_to_a_key => sparse_edge_obs(vec![], vec![indel]),
      },
      impute_missing_data: false,
      inheritance: Inheritance::ALL,
    };
    let node_states = keymap! {
      root_key => SparseNodeState::leaf(&root_seq),
      a_key => SparseNodeState::leaf(&seq![c(b'A'); 8]),
    };

    let changes = RerootResult {
      inverted_edge_keys: vec![edge_to_a_key],
      ..RerootResult::unchanged(a_key)
    };

    let recon = reroot_sparse(
      vec![SparseReconstruction::seeded(partition, gtr, node_states)],
      &graph,
      &changes,
    )?
    .remove(0);

    let mut expected = root_seq;
    expected[2] = alphabet.gap();
    expected[3] = alphabet.gap();
    assert_eq!(
      recon.partition.root_sequence, expected,
      "root_sequence should have gaps at positions 2-3 after indel-based reroot"
    );

    Ok(())
  }

  #[test]
  fn test_reroot_root_sequence_multi_hop() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)AB:0.1,C:0.3)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params::default())?;

    let root_key = find_node_key_by_name(&graph, &names, "root").ok_or_else(|| make_report!("root not found"))?;
    let ab_key = find_node_key_by_name(&graph, &names, "AB").ok_or_else(|| make_report!("AB not found"))?;
    let a_key = find_node_key_by_name(&graph, &names, "A").ok_or_else(|| make_report!("A not found"))?;
    let b_key = find_node_key_by_name(&graph, &names, "B").ok_or_else(|| make_report!("B not found"))?;
    let c_key = find_node_key_by_name(&graph, &names, "C").ok_or_else(|| make_report!("C not found"))?;

    let edge_root_ab = graph
      .get_edges()
      .find(|e| e.source() == root_key && e.target() == ab_key)
      .map(|e| e.key())
      .ok_or_else(|| make_report!("Edge root->AB not found"))?;
    let edge_ab_a = graph
      .get_edges()
      .find(|e| e.source() == ab_key && e.target() == a_key)
      .map(|e| e.key())
      .ok_or_else(|| make_report!("Edge AB->A not found"))?;

    let root_seq = Seq::try_from_slice(b"ACGTACGT")?;
    let sub1 = Sub::new(c(b'A'), 0_usize, c(b'G'))?;
    let sub2 = Sub::new(c(b'G'), 0_usize, c(b'T'))?;
    let sub3 = Sub::new(c(b'C'), 1_usize, c(b'A'))?;

    let partition = PartitionMarginalSparse {
      alphabet: alphabet.clone(),
      length: 8,
      total_length: 8,
      root_sequence: root_seq.clone(),
      obs_nodes: keymap! {
        root_key => SparseNodeObs::new(&root_seq, &alphabet),
        ab_key => SparseNodeObs::new(&seq![c(b'A'); 8], &alphabet),
        a_key => SparseNodeObs::new(&seq![c(b'A'); 8], &alphabet),
        b_key => SparseNodeObs::new(&seq![c(b'A'); 8], &alphabet),
        c_key => SparseNodeObs::new(&seq![c(b'A'); 8], &alphabet),
      },
      obs_edges: keymap! {
        edge_root_ab => fitch_edge_obs(vec![sub1]),
        edge_ab_a => fitch_edge_obs(vec![sub2, sub3]),
      },
      impute_missing_data: false,
      inheritance: Inheritance::ALL,
    };
    let node_states = keymap! {
      root_key => SparseNodeState::leaf(&root_seq),
      ab_key => SparseNodeState::leaf(&seq![c(b'A'); 8]),
      a_key => SparseNodeState::leaf(&seq![c(b'A'); 8]),
    };

    let changes = RerootResult {
      inverted_edge_keys: vec![edge_ab_a, edge_root_ab],
      ..RerootResult::unchanged(a_key)
    };

    let recon = reroot_sparse(
      vec![SparseReconstruction::seeded(partition, gtr, node_states)],
      &graph,
      &changes,
    )?
    .remove(0);

    let mut expected = root_seq;
    expected[0] = c(b'T');
    expected[1] = c(b'A');
    assert_eq!(
      recon.partition.root_sequence, expected,
      "root_sequence should reflect cumulative subs across multi-hop reroot"
    );

    Ok(())
  }

  #[test]
  fn test_reroot_tree_sparse_flow_does_not_panic() -> Result<(), Report> {
    let aln = gap_free_alignment()?;
    let nwk_parsed = nwk_read(TREE_NEWICK.as_bytes())?;
    let mut names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let constraints = date_constraints(&names, &graph);

    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params {
      alphabet: AlphabetName::Nuc,
      ..JC69Params::default()
    })?;

    let fitch = create_fitch_partition(&graph, alphabet, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;
    let (partition, node_states) = fitch.into_marginal_sparse(&graph)?;
    let sparse_partition = PartitionSet::Sparse(vec![SparseReconstruction::seeded(partition, gtr, node_states)]);
    let branch_model = BranchModel::Marginal(sparse_partition);

    let initial_leaf_count = graph.get_leaves().count();

    let branch_model = match branch_model {
      BranchModel::Marginal(partition) => BranchModel::Marginal(
        partition
          .marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?
          .0,
      ),
      BranchModel::Input(model) => BranchModel::Input(model),
    };

    let RerootedTree {
      graph,
      branch_lengths,
      branch_model,
      fit: fit_clock_model_1,
    } = reroot_tree(
      graph,
      branch_lengths,
      branch_model,
      &constraints,
      &RerootFitParams {
        outliers: &BTreeSet::new(),
        clock_rate: None,
        reroot_params: Some(&RerootParams::new(RerootSpec::default(), true)),
      },
      &mut names,
      &NoopCancel,
      &NoopProgress,
    )?;
    let ClockFit {
      model: clock_model_1, ..
    } = fit_clock_model_1.into_clock_fit()?;

    let _ = graph.get_exactly_one_root()?;
    assert_eq!(
      graph.get_leaves().count(),
      initial_leaf_count,
      "Leaf count should be unchanged after first reroot"
    );

    let r_squared_1 = clock_model_1.r_squared();

    let RerootedTree {
      graph,
      fit: fit_clock_model_2,
      ..
    } = reroot_tree(
      graph,
      branch_lengths,
      branch_model,
      &constraints,
      &RerootFitParams {
        outliers: &BTreeSet::new(),
        clock_rate: Some(clock_model_1.clock_rate()),
        reroot_params: Some(&RerootParams::new(RerootSpec::default(), true)),
      },
      &mut names,
      &NoopCancel,
      &NoopProgress,
    )?;
    let ClockFit {
      model: clock_model_2, ..
    } = fit_clock_model_2.into_clock_fit()?;

    let _ = graph.get_exactly_one_root()?;
    assert_eq!(
      graph.get_leaves().count(),
      initial_leaf_count,
      "Leaf count should be unchanged after second reroot"
    );

    if let (Some(r2_1), Some(r2_2)) = (r_squared_1, clock_model_2.r_squared()) {
      assert!(
        r2_2 >= r2_1 - 1e-6,
        "Second reroot R² ({r2_2}) should be >= first R² ({r2_1})"
      );
    }

    let chisq_1 = clock_model_1.chisq().expect("First clock model should have chisq");
    assert!(
      chisq_1.is_finite() && chisq_1 >= 0.0,
      "First chisq should be finite and non-negative"
    );

    Ok(())
  }
}
