#[cfg(test)]
mod tests {
  use crate::test_utils::gen_alignment_with_indels;
  use proptest::prelude::*;
  use proptest::test_runner::RngSeed;
  use treetime_utils::pretty_assert_map_abs_diff_eq;

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 128,
      rng_seed: RngSeed::Fixed(20_261_228),
      ..ProptestConfig::default()
    })]

    /// Dense inference shares no likelihood code with sparse, so it is the reference for sparse without folding.
    #[test]
    fn test_prop_sparse_without_folding_matches_dense(seqs in gen_alignment_with_indels()) {
      let (dense, sparse) = helpers::dense_and_sparse(&seqs).unwrap();

      pretty_assert_map_abs_diff_eq!(dense, sparse, epsilon = 1e-9);
    }
  }

  mod helpers {
    use crate::cancel::NoopCancel;
    use crate::make_report;
    use crate::optimize::likelihood::evaluate_partitions_log_lh_only;
    use crate::partition::marginal::reconstruction::{MarginalReconstruction, SparseReconstruction};
    use crate::partition::marginal::sparse::partition::FoldTolerance;
    use crate::test_utils::{BuiltPartitions, built_partitions, make_nonuniform_gtr, run_dense_marginal};
    use eyre::Report;
    use itertools::{Itertools, izip};
    use std::collections::BTreeMap;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::EdgeMap;
    use treetime_primitives::{AlignmentRecord, Seq};

    const LENGTHS: [f64; 3] = [0.01, 0.1, 1.0];

    type Summary = BTreeMap<String, f64>;

    pub(super) fn dense_and_sparse(seqs: &[Seq]) -> Result<(Summary, Summary), Report> {
      let names = (0..seqs.len()).map(|sample| format!("s{sample}")).collect_vec();
      let BuiltPartitions {
        tree, from_alignment, ..
      } = built_partitions(&names, seqs)?;
      let lengths: EdgeMap<f64> = tree
        .branch_lengths
        .iter()
        .map(|(key, length)| (key, length.unwrap_or(0.0)))
        .collect();
      let records = izip!(&names, seqs)
        .map(|(name, seq)| AlignmentRecord {
          name: name.clone(),
          seq: seq.clone(),
        })
        .collect_vec();

      let (dense_log_lh, dense) = run_dense_marginal(
        &tree.graph,
        &tree.branch_lengths,
        &tree.names,
        &records,
        make_nonuniform_gtr()?,
      )?;

      let (mut partition, node_states) = from_alignment.into_marginal_sparse(&tree.graph)?;
      partition.fold = FoldTolerance::EXACT;
      let (sparse, sparse_log_lh) = SparseReconstruction::seeded(partition, make_nonuniform_gtr()?, node_states)
        .marginal_update(&tree.graph, &lengths, &NoopCancel)?;

      let dense_posteriors: Summary = dense
        .node_states
        .iter()
        .flat_map(|(key, node)| {
          node
            .profile
            .dis
            .indexed_iter()
            .map(move |((pos, i), &p)| (format!("node {key} site {pos} state {i}"), p))
        })
        .collect();
      let mut expected = summary(&tree.graph, &lengths, &MarginalReconstruction::Dense(dense))?;
      expected.insert("log_lh".to_owned(), dense_log_lh);
      let sequences = sparse.likelihood_keys(&tree.graph)?;
      let mut actual_posteriors = Summary::new();
      let schedule = treetime_graph::schedule::GraphSchedule::new(&tree.graph)?;
      for node in tree.graph.get_nodes() {
        let key = node.key();
        let node_posterior = sparse.node_posterior(&schedule, key)?;
        for (pos, &state) in sequences[&key].iter().enumerate() {
          {
            let posterior = node_posterior
              .posterior_at(pos, state)
              .ok_or_else(|| make_report!("Node {key} has no posterior at site {pos}"))?;
            for (i, &p) in posterior.dis.iter().enumerate() {
              let name = format!("node {key} site {pos} state {i}");
              expected.insert(name.clone(), dense_posteriors[&name]);
              actual_posteriors.insert(name, p);
            }
          }
        }
      }
      let mut actual = summary(&tree.graph, &lengths, &MarginalReconstruction::Sparse(sparse))?;
      actual.insert("log_lh".to_owned(), sparse_log_lh.value());
      actual.extend(actual_posteriors);
      Ok((expected, actual))
    }

    fn summary(
      graph: &Graph,
      lengths: &EdgeMap<f64>,
      reconstruction: &MarginalReconstruction,
    ) -> Result<Summary, Report> {
      graph
        .get_edges()
        .map(|edge| edge.key())
        .cartesian_product(LENGTHS)
        .map(|(edge, length)| -> Result<_, Report> {
          let contribution = [reconstruction.view().create_edge_contribution(edge)?];
          let change = evaluate_partitions_log_lh_only(&contribution, length)?.value()
            - evaluate_partitions_log_lh_only(&contribution, lengths[&edge])?.value();
          Ok((format!("edge {edge} t={length}"), change))
        })
        .collect()
    }
  }
}
