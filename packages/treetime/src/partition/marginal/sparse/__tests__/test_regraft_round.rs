#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::indel::IndelPolicy;
  use crate::optimize::params::{OptimizeLoopSettings, RegraftSettings, TopologyOps};
  use crate::optimize::run_loop::run_optimize_loop;
  use crate::optimize::topology::regraft::regraft_moves_in_partitions;
  use crate::partition::marginal::sparse::attach::AttachLengths;
  use crate::partition::marginal::sparse::regraft_round::{apply_moves, non_overlapping, propose_moves};
  use crate::partition::marginal::sparse::walk::{Regraft, apply_regraft, prunable};
  use crate::partition::set::PartitionSet;
  use crate::progress::NoopProgress;
  use crate::test_utils::{TestDataset, make_nonuniform_gtr, run_sparse_marginal};
  use eyre::Report;
  use itertools::Itertools;
  use ndarray::Array1;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::sync::random::{get_random_number_generator, random_choice};
  use treetime_utils::{make_report, pretty_assert_abs_diff_eq};

  #[test]
  fn test_regraft_round_moves_realise_their_gains_alone_and_repair_the_partitions_together() -> Result<(), Report> {
    let Perturbed {
      graph,
      lengths,
      names,
      aln,
    } = perturbed_zika()?;
    let n_nodes = graph.num_nodes();
    let log_lh = |graph: &Graph, lengths: &EdgeMap<f64>, names: &NodeNames| -> Result<_, Report> {
      let lengths = lengths.iter().map(|(edge, &length)| (edge, Some(length))).collect();
      run_sparse_marginal(graph, &lengths, names, &aln, make_nonuniform_gtr()?)
    };
    let (before, reconstruction) = log_lh(&graph, &lengths, &names)?;
    let params = RegraftSettings {
      min_gain: 1e-3,
      max_radius: 6,
      drop: 10.0,
      optimize: 3,
      slack: None,
    };
    let proposed = propose_moves(
      std::slice::from_ref(&reconstruction),
      &graph,
      &lengths,
      params,
      &NoopCancel,
    )?;
    let chosen = non_overlapping(&graph, proposed.moves)?;
    assert!(chosen.len() >= 5, "{} moves chosen", chosen.len());

    let predicted = chosen
      .iter()
      .map(|regraft_move| regraft_move.gain)
      .collect::<Array1<f64>>();
    let realised_alone = chosen
      .iter()
      .map(|regraft_move| {
        let (mut graph, mut lengths, mut names) = (graph.clone(), lengths.clone(), names.clone());
        apply_moves(&mut graph, &mut lengths, std::slice::from_ref(regraft_move))?;
        name_new_nodes(&graph, &mut names, n_nodes);
        Ok(log_lh(&graph, &lengths, &names)?.0 - before)
      })
      .collect::<Result<Array1<f64>, Report>>()?;
    pretty_assert_abs_diff_eq!(predicted, realised_alone, epsilon = 1e-9);

    let (mut local_graph, mut local_lengths, mut local) = (graph.clone(), lengths.clone(), vec![reconstruction]);
    regraft_moves_in_partitions(&mut local_graph, &mut local, &mut local_lengths, &chosen)?;
    let (mut graph, mut lengths, mut names) = (graph, lengths, names);
    apply_moves(&mut graph, &mut lengths, &chosen)?;
    name_new_nodes(&graph, &mut names, n_nodes);
    let (rebuilt, _) = log_lh(&graph, &lengths, &names)?;
    let repaired = local
      .into_iter()
      .map(|part| {
        Ok(
          part
            .reconcile_node_states(&local_graph)
            .marginal_update(&local_graph, &local_lengths, &NoopCancel)?
            .1
            .value(),
        )
      })
      .sum::<Result<f64, Report>>()?;
    pretty_assert_abs_diff_eq!(rebuilt, repaired, epsilon = 1e-9);
    Ok(())
  }

  #[test]
  fn test_the_optimize_loop_with_regrafts_ends_above_the_loop_without() -> Result<(), Report> {
    let Perturbed {
      graph,
      lengths,
      names,
      aln,
    } = perturbed_zika()?;
    let branch_lengths: EdgeMap<Option<f64>> = lengths.iter().map(|(edge, &length)| (edge, Some(length))).collect();
    let (_, reconstruction) = run_sparse_marginal(&graph, &branch_lengths, &names, &aln, make_nonuniform_gtr()?)?;
    let run = |regraft: Option<RegraftSettings>| -> Result<f64, Report> {
      let mut graph = graph.clone();
      let settings = OptimizeLoopSettings {
        indel_policy: IndelPolicy::Exclude,
        topology_ops: TopologyOps {
          regraft,
          ..TopologyOps::default()
        },
        ..OptimizeLoopSettings::default()
      };
      let result = run_optimize_loop(
        &mut graph,
        PartitionSet::Sparse(vec![reconstruction.clone()]),
        &settings,
        branch_lengths.clone(),
        names.clone(),
        &NoopCancel,
        &NoopProgress,
      )?;
      let last = result.trace.last().ok_or_else(|| make_report!("empty trace"))?;
      Ok(last.log_lh.value())
    };
    let without = run(None)?;
    let with = run(Some(RegraftSettings::default()))?;
    assert!(with > without + 100.0, "with regrafts {with:.3}, without {without:.3}");
    Ok(())
  }

  #[test]
  fn test_the_optimize_loop_fits_the_regrafted_tree_when_the_regraft_phase_reaches_the_iteration_limit()
  -> Result<(), Report> {
    let Perturbed {
      mut graph,
      mut lengths,
      names,
      aln,
    } = perturbed_zika()?;
    let internal = graph
      .get_edges()
      .map(|edge| edge.key())
      .filter(|&edge| graph.edge_endpoints(edge).is_ok_and(|(_, child)| !graph.is_leaf(child)))
      .step_by(3)
      .collect_vec();
    for edge in internal {
      graph.collapse_edge(edge)?;
      lengths.remove(edge);
    }
    graph.build()?;
    let branch_lengths: EdgeMap<Option<f64>> = lengths.iter().map(|(edge, &length)| (edge, Some(length))).collect();
    let (_, reconstruction) = run_sparse_marginal(&graph, &branch_lengths, &names, &aln, make_nonuniform_gtr()?)?;
    for max_iter in 1..=3 {
      let mut graph = graph.clone();
      let settings = OptimizeLoopSettings {
        max_iter,
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps {
          regraft: Some(RegraftSettings::default()),
          ..TopologyOps::default()
        },
        ..OptimizeLoopSettings::default()
      };
      let result = run_optimize_loop(
        &mut graph,
        PartitionSet::Sparse(vec![reconstruction.clone()]),
        &settings,
        branch_lengths.clone(),
        names.clone(),
        &NoopCancel,
        &NoopProgress,
      )?;
      let last = result.trace.last().ok_or_else(|| make_report!("empty trace"))?;
      assert!(
        last.log_lh.value().is_finite(),
        "max_iter {max_iter}: {}",
        last.log_lh.value()
      );
    }
    Ok(())
  }

  struct Perturbed {
    graph: Graph,
    lengths: EdgeMap<f64>,
    names: NodeNames,
    aln: Vec<AlignmentRecord>,
  }

  fn perturbed_zika() -> Result<Perturbed, Report> {
    let NwkParse {
      mut graph,
      branch_lengths,
      mut names,
      ..
    } = nwk_read(TestDataset::Zika86.tree().as_bytes())?;
    let aln = TestDataset::Zika86.alignment()?;
    let mut lengths = branch_lengths_or_zero(&branch_lengths)
      .into_iter()
      .map(|(edge, length)| (edge, length.max(1e-4)))
      .collect::<EdgeMap<f64>>();
    let n_nodes = graph.num_nodes();
    perturb(&mut graph, &mut lengths, 15, 20_261_214)?;
    name_new_nodes(&graph, &mut names, n_nodes);
    Ok(Perturbed {
      graph,
      lengths,
      names,
      aln,
    })
  }

  fn name_new_nodes(graph: &Graph, names: &mut NodeNames, n_nodes: usize) {
    for node in graph
      .get_nodes()
      .map(|node| node.key())
      .filter(|node| node.as_usize() >= n_nodes)
    {
      names.name_new_node(node);
    }
  }

  fn perturb(graph: &mut Graph, lengths: &mut EdgeMap<f64>, n_moves: usize, seed: u64) -> Result<(), Report> {
    let mut rng = get_random_number_generator(seed);
    for _ in 0..n_moves {
      let edges = graph.get_edges().map(|edge| edge.key()).collect_vec();
      let candidates = edges
        .iter()
        .copied()
        .filter(|&edge| prunable(graph, edge).unwrap_or(false))
        .collect_vec();
      let pruned = random_choice(candidates, &mut rng)?;
      let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
      let (_, above) = graph.node_parent(parent)?.ok_or_else(|| make_report!("no parent"))?;
      let sibling_edge = graph
        .get_edges()
        .map(|edge| edge.key())
        .find(|&edge| edge != pruned && graph.edge_endpoints(edge).is_ok_and(|(from, _)| from == parent))
        .ok_or_else(|| make_report!("no sibling"))?;
      let targets = edges
        .iter()
        .copied()
        .filter(|&edge| edge != pruned && edge != above && edge != sibling_edge)
        .filter(|&edge| {
          graph
            .edge_endpoints(edge)
            .is_ok_and(|(_, child)| !below(graph, child, subtree_root))
        })
        .collect_vec();
      let target = random_choice(targets, &mut rng)?;
      let length = lengths[&target];
      apply_regraft(
        graph,
        lengths,
        pruned,
        &Regraft {
          edge: target,
          radius: 1,
          lengths: AttachLengths {
            to_parent: length / 2.0,
            to_child: length / 2.0,
            to_subtree: lengths[&pruned],
          },
          log_lh: 0.0,
        },
      )?;
    }
    Ok(())
  }

  fn below(graph: &Graph, node: GraphNodeKey, root: GraphNodeKey) -> bool {
    let mut current = node;
    loop {
      if current == root {
        return true;
      }
      match graph.node_parent(current) {
        Ok(Some((parent, _))) => current = parent,
        _ => return false,
      }
    }
  }
}
