#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::topology::regraft::regraft_moves_in_partitions;
  use crate::partition::marginal::sparse::attach::AttachLengths;
  use crate::partition::marginal::sparse::regraft_round::{apply_moves, non_overlapping, propose_moves};
  use crate::partition::marginal::sparse::walk::{Regraft, WalkParams, apply_regraft, prunable};
  use crate::test_utils::{
    NUC_ALPHABET, TestDataset, make_nonuniform_gtr, run_sparse_marginal, sparse_log_lh_accuracy,
  };
  use eyre::Report;
  use itertools::Itertools;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::{make_report, pretty_assert_abs_diff_eq};
  use treetime_utils::sync::random::{get_random_number_generator, random_choice};

  #[test]
  fn test_regraft_round_realises_the_predicted_gains_of_its_moves() -> Result<(), Report> {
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

    let log_lh = |graph: &Graph, lengths: &EdgeMap<f64>, names: &NodeNames| -> Result<_, Report> {
      let lengths = lengths.iter().map(|(edge, &length)| (edge, Some(length))).collect();
      run_sparse_marginal(graph, &lengths, names, &aln, make_nonuniform_gtr()?)
    };
    let (before, reconstruction) = log_lh(&graph, &lengths, &names)?;
    let params = WalkParams {
      max_radius: 6,
      drop: 10.0,
      optimize: 3,
    };
    let proposed = propose_moves(std::slice::from_ref(&reconstruction), &graph, &lengths, params, 1e-3)?;
    let chosen = non_overlapping(&graph, proposed)?;
    let predicted: f64 = chosen.iter().map(|regraft_move| regraft_move.gain).sum();
    let (mut local_graph, mut local_lengths, mut local) = (graph.clone(), lengths.clone(), vec![reconstruction]);
    regraft_moves_in_partitions(&mut local_graph, &mut local, &mut local_lengths, &chosen)?;
    apply_moves(&mut graph, &mut lengths, &chosen)?;
    name_new_nodes(&graph, &mut names, n_nodes);
    let (after, _) = log_lh(&graph, &lengths, &names)?;
    let realised = after - before;
    let local_after = local
      .into_iter()
      .map(|part| Ok(part.reconcile_node_states(&local_graph).marginal_update(&local_graph, &local_lengths, &NoopCancel)?.1.value()))
      .sum::<Result<f64, Report>>()?;

    let accuracy = sparse_log_lh_accuracy(aln.iter().map(|record: &AlignmentRecord| &record.seq), &NUC_ALPHABET);
    let tolerance = 0.005 * predicted + (chosen.len() + 1).to_f64_exact() * 3.0 * accuracy;
    assert!(chosen.len() >= 5, "{} moves chosen", chosen.len());
    assert!(
      (realised - predicted).abs() <= tolerance,
      "{} moves: predicted {predicted:.3}, realised {realised:.3}, tolerance {tolerance:.3}",
      chosen.len()
    );
    pretty_assert_abs_diff_eq!(after, local_after, epsilon = 1e-9 + 2.0 * accuracy);
    Ok(())
  }

  fn name_new_nodes(graph: &Graph, names: &mut NodeNames, n_nodes: usize) {
    for node in graph.get_nodes().map(|node| node.key()).filter(|node| node.as_usize() >= n_nodes) {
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
