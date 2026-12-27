#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
  use crate::partition::marginal::sparse::reroot::reroot_sparse;
  use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeObs, SparseNodeState};
  use crate::progress::NoopProgress;
  use crate::reroot::date_free::{LengthsAdvice, reroot_date_free};
  use crate::reroot::params::RerootSpec;
  use crate::seq::mutation::Sub;
  use crate::test_utils::{
    deletion, find_edge_key, find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick,
    sparse_edge_obs,
  };
  use eyre::Report;
  use helpers::c;
  use itertools::Itertools;
  use rstest::rstest;
  use treetime_graph::keymap;
  use treetime_graph::scope::Inheritance;
  use treetime_utils::pretty_assert_abs_diff_eq;

  use pretty_assertions::assert_eq;
  use treetime_graph::reroot::{RerootResult, remove_stem_root};
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::Seq;

  #[test]
  fn test_sparse_reroot_stem_removal_gives_the_root_the_stem_child_sequence() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)R:0.001)STEM;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).expect("named node exists");
    let (stem_key, r_key, a_key, b_key) = (key("STEM"), key("R"), key("A"), key("B"));
    let edge = |source: &str, target: &str| find_edge_key(&graph, &names, source, target).expect("edge exists");
    let (stem_edge, r_a_edge, r_b_edge) = (edge("STEM", "R"), edge("R", "A"), edge("R", "B"));
    let stem_seq = Seq::try_from_slice(b"ACGTACGT")?;
    let r_seq = Seq::try_from_slice(b"ACTTA--T")?;
    let partition = PartitionMarginalSparse {
      alphabet: alphabet.clone(),
      length: 8,
      total_length: 8,
      root_sequence: stem_seq.clone(),
      obs_nodes: keymap! {
        stem_key => SparseNodeObs::new(&stem_seq, &alphabet),
        r_key => SparseNodeObs::new(&r_seq, &alphabet),
        a_key => SparseNodeObs::new(&r_seq, &alphabet),
        b_key => SparseNodeObs::new(&r_seq, &alphabet),
      },
      obs_edges: keymap! {
        stem_edge => sparse_edge_obs(
          vec![Sub::new(c(b'G'), 2_usize, c(b'T'))?],
          vec![deletion((5, 7), Seq::try_from_slice(b"CG")?)],
        ),
        r_a_edge => SparseEdgeObs::default(),
        r_b_edge => SparseEdgeObs::default(),
      },
      inheritance: Inheritance::ALL,
    };
    let node_states = keymap! {
      stem_key => SparseNodeState::default(),
      r_key => SparseNodeState::default(),
      a_key => SparseNodeState::default(),
      b_key => SparseNodeState::default(),
    };
    let stem = remove_stem_root(&mut graph, stem_key)?.expect("STEM has one child");
    let changes = RerootResult {
      stem_removal: Some(stem),
      ..RerootResult::unchanged(r_key)
    };

    let recon = reroot_sparse(
      vec![SparseReconstruction::seeded(
        partition,
        jc69(JC69Params::default())?,
        node_states,
      )],
      &graph,
      &changes,
    )?
    .remove(0);

    assert_eq!(r_seq, recon.partition.root_sequence);
    assert_eq!(
      vec![r_key, a_key, b_key].into_iter().sorted().collect_vec(),
      recon.partition.obs_nodes.keys().collect_vec()
    );
    assert_eq!(
      vec![r_a_edge, r_b_edge].into_iter().sorted().collect_vec(),
      recon.partition.obs_edges.keys().collect_vec()
    );
    assert_eq!(
      vec![r_key, a_key, b_key].into_iter().sorted().collect_vec(),
      recon.node_states.keys().collect_vec()
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::into_a_clade_without_data("((A:0.1,B:0.1)X:0.1,C:0.1)R;", ">A\nN\n>B\nN\n>C\nA\n")]
  #[case::observed_below_gaps("(A:0.2,((B:0.01,C:0.01)Y:0.01,D:0.01)Z:0.01,E:0.01)R;", ">A\nAAA\n>B\nAGA\n>C\nA-A\n>D\nA-A\n>E\nA-A\n")]
  #[case::away_from_a_gapped_root(  "(A:0.1,B:0.1,C:0.1)R;",         ">A\nAAA\n>B\nA-A\n>C\nA-A\n")]
  #[trace]
  fn test_sparse_reroot_keeps_log_lh(#[case] tree: &str, #[case] data: &str) -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let (expected, reconstruction) = run_sparse_marginal_with_newick(tree, data, &model)?;
    let mut parsed = nwk_read(tree.as_bytes())?;
    let key = find_node_key_by_name(&parsed.graph, &parsed.names, "A").expect("named node exists");
    let changes = reroot_date_free(
      &mut parsed.graph,
      &mut parsed.branch_lengths,
      &RerootSpec::Tips(vec![key]),
      &|_| false,
      LengthsAdvice::InitialBranchLengths,
      &mut parsed.names,
      &NoopProgress,
    )?;
    let rerooted = reroot_sparse(vec![reconstruction], &parsed.graph, &changes)?.remove(0);
    rerooted.check_fitch_counts(&parsed.graph)?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let (_, actual) = rerooted.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    pretty_assert_abs_diff_eq!(expected, actual.value(), epsilon = 1e-12);
    Ok(())
  }

  #[test]
  fn test_sparse_reroot_every_internal_node_and_back() -> Result<(), Report> {
    let tree = "((A:0.1,B:0.2,C:0.15)X:0.07,(D:0.12,(E:0.1,F:0.2)Z:0.1)Y:0.1,G:0.11)R;";
    let alignment =
      ">A\nAA--RNACN\n>B\nAC--ANATN\n>C\nATNNGNACN\n>D\nAYGGANTCN\n>E\nAGGGN--CN\n>F\nAGGAN--CN\n>G\nAAGATTACN\n";
    check_internal_reroots(tree, alignment, &make_nonuniform_gtr()?, None)
  }

  #[test]
  fn repeated_insertion_priors_survive_rerooting() -> Result<(), Report> {
    use crate::partition::marginal::__tests__::test_insertion_origins::repeated_insertion_cases;
    let model = make_nonuniform_gtr()?;
    let (tree, cases) = repeated_insertion_cases(&model)?;
    for (alignment, expected) in cases {
      check_internal_reroots(tree, &alignment, &model, Some(expected))?;
    }
    Ok(())
  }

  fn check_internal_reroots(
    tree: &str,
    alignment: &str,
    model: &crate::gtr::gtr::GTR,
    analytic: Option<f64>,
  ) -> Result<(), Report> {
    use crate::test_utils::{nuc_records, run_sparse_marginal};
    use treetime_graph::reroot::apply_reroot_topology;
    let records = nuc_records(alignment)?;
    let parsed = nwk_read(tree.as_bytes())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let rebuild = |graph: &treetime_graph::graph::Graph| {
      run_sparse_marginal(graph, &parsed.branch_lengths, &parsed.names, &records, model.clone())
    };
    let (initial_lh, initial) = rebuild(&parsed.graph)?;
    let expected = analytic.unwrap_or(initial_lh);
    pretty_assert_abs_diff_eq!(expected, initial_lh, epsilon = 1e-9);
    let root = parsed.graph.get_exactly_one_root()?.key();
    helpers::check_edges(&parsed.graph, &initial, &lengths, expected)?;
    for node in parsed.graph.get_nodes() {
      let target = node.key();
      if target == root || parsed.graph.is_leaf(target) {
        continue;
      }
      let mut graph = parsed.graph.clone();
      let mut carried = initial.clone();
      for (from, to) in [(root, target), (target, root)] {
        let changes = RerootResult {
          inverted_edge_keys: apply_reroot_topology(&mut graph, from, to)?,
          ..RerootResult::unchanged(to)
        };
        let rerooted = reroot_sparse(vec![carried], &graph, &changes)?.remove(0);
        assert!(rerooted.counts.is_none());
        rerooted.check_fitch_counts(&graph)?;
        let (updated, actual) = rerooted.marginal_update(&graph, &lengths, &NoopCancel)?;
        let (fresh_lh, fresh) = rebuild(&graph)?;
        pretty_assert_abs_diff_eq!(expected, actual.value(), epsilon = 1e-9);
        pretty_assert_abs_diff_eq!(expected, fresh_lh, epsilon = 1e-9);
        helpers::check_edges(&graph, &updated, &lengths, expected)?;
        helpers::check_posteriors(&graph, &updated, &fresh)?;
        carried = updated;
      }
    }
    Ok(())
  }

  mod helpers {
    use crate::partition::marginal::reconstruction::SparseReconstruction;
    use crate::partition::marginal::sparse::edge_profiles::visit_edge_profiles;

    use eyre::Report;
    use ndarray::{Array1, aview1};
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::{EdgeMap, NodeMap};
    use treetime_graph::schedule::GraphSchedule;
    use treetime_primitives::AsciiChar;
    use treetime_utils::cast::ToF64Exact;
    use treetime_utils::interval::range::range_contains;

    use treetime_utils::pretty_assert_abs_diff_eq;

    pub(super) fn check_edges(
      graph: &Graph,
      recon: &SparseReconstruction,
      lengths: &EdgeMap<f64>,
      expected: f64,
    ) -> Result<(), Report> {
      let schedule = GraphSchedule::new(graph)?;
      let labels = crate::test_utils::profile_node_sequences(&recon.partition, &schedule, &recon.node_states)?;
      for (key, _) in &recon.partition.obs_edges {
        let backward = &recon.edges.backward[&key];
        let forward = &recon.edges.forward[&key];
        let transition = recon.gtr.expQt(lengths[&key]);
        let mut total = backward.msg_to_parent.log_lh.value() + forward.msg_to_child.log_lh.value();
        visit_edge_profiles(backward, forward, |pair| {
          let probability = aview1(pair.subtree).dot(&transition.dot(&aview1(pair.outside)));
          total += pair.count.to_f64_exact() * probability.ln();
        })?;
        // Edge pairs cover inherited sites only. Check each new component
        // independently against its equilibrium prior, without group counts.
        let (_, child) = graph.edge_endpoints(key)?;
        for &(start, end) in &backward.origins {
          for pos in start..end {
            let row = backward.msg_to_parent.profile_at(pos, labels[&child][pos]).unwrap();
            total += aview1(row).dot(recon.gtr.pi()).ln();
          }
        }
        pretty_assert_abs_diff_eq!(expected, total, epsilon = 1e-9);
      }
      Ok(())
    }

    fn posteriors(graph: &Graph, recon: &SparseReconstruction) -> Result<NodeMap<Vec<Array1<f64>>>, Report> {
      let schedule = GraphSchedule::new(graph)?;
      let sequences = crate::test_utils::profile_node_sequences(&recon.partition, &schedule, &recon.node_states)?;
      let mut rows: NodeMap<Vec<Array1<f64>>> = NodeMap::new();
      for &key in schedule.preorder() {
        let mut sites = Vec::new();
        let posterior = recon.posterior(&schedule, key);
        for (pos, &state) in sequences[&key].iter().enumerate() {
          let profile = posterior
            .profile_at(pos, state)
            .unwrap_or_else(|| panic!("Missing posterior at {key} site {pos} state {state}"));
          sites.push(aview1(profile).to_owned());
        }
        rows.insert(key, sites);
      }
      Ok(rows)
    }

    pub(super) fn check_posteriors(
      graph: &Graph,
      a: &SparseReconstruction,
      b: &SparseReconstruction,
    ) -> Result<(), Report> {
      let fresh = posteriors(graph, b)?;
      for (key, sites) in &posteriors(graph, a)? {
        for (pos, row) in sites.iter().enumerate() {
          // A gap has no residue posterior. A fresh Fitch run can place
          // an equally parsimonious deletion differently at the new root.
          let absent = |r: &SparseReconstruction| range_contains(&r.partition.obs_nodes[&key].ranges.gaps, pos);
          if absent(a) || absent(b) {
            continue;
          }
          pretty_assert_abs_diff_eq!(row.view(), fresh[&key][pos].view(), epsilon = 1e-9);
        }
      }
      Ok(())
    }

    pub(super) fn c(byte: u8) -> AsciiChar {
      AsciiChar::from_byte_unchecked(byte)
    }
  }
}
