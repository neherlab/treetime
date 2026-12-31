#[cfg(test)]
mod tests {
  use crate::test_utils::gen_alignment_with_indels;
  use proptest::prelude::{ProptestConfig, prop, proptest};
  use proptest::test_runner::RngSeed;

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 200,
      rng_seed: RngSeed::Fixed(20_261_215),
      ..ProptestConfig::default()
    })]

    #[test]
    fn test_prop_path_states_match_node_sequences(
      seqs in gen_alignment_with_indels(),
      ranges in prop::collection::vec((0.0..1.0_f64, 0.0..1.0_f64), 0..4),
      listed in prop::collection::vec(0.0..1.0_f64, 0..6),
    ) {
      helpers::check(&seqs, &ranges, &listed).unwrap();
    }
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::cancel::NoopCancel;
    use crate::partition::fitch::partition::PartitionFitch;
    use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates, count_states};
    use crate::partition::marginal::sparse::reconstruct::mark_unknown;
    use crate::test_utils::fitch_node_sequences;
    use crate::test_utils::{BuiltPartitions, built_partitions};
    use eyre::Report;
    use itertools::Itertools;
    use pretty_assertions::assert_eq;
    use treetime_graph::graph::Graph;
    use treetime_graph::schedule::GraphSchedule;
    use treetime_primitives::{AsciiChar, Seq};
    use treetime_utils::cast::{ToF64Exact, f64_to_usize_saturating};
    use treetime_utils::interval::range_union::range_union;

    pub(super) fn check(seqs: &[Seq], ranges: &[(f64, f64)], listed: &[f64]) -> Result<(), Report> {
      let names = (0..seqs.len()).map(|sample| format!("s{sample}")).collect_vec();
      let BuiltPartitions {
        tree,
        from_alignment,
        from_samples,
      } = built_partitions(&names, seqs)?;
      let length = seqs[0].len();
      let at = |fraction: f64| f64_to_usize_saturating((fraction * length.to_f64_exact()).floor()).min(length);
      let ranges = range_union(&[ranges
        .iter()
        .map(|&(a, b)| (at(a.min(b)), at(a.max(b))))
        .filter(|(start, end)| start < end)
        .collect()]);
      let listed = listed
        .iter()
        .map(|&f| at(f).min(length - 1))
        .sorted()
        .dedup()
        .collect_vec();
      check_partition(&tree.graph, from_alignment, &ranges, &listed)?;
      check_partition(&tree.graph, from_samples, &ranges, &listed)
    }

    fn check_partition(
      graph: &Graph,
      fitch: PartitionFitch,
      ranges: &[(usize, usize)],
      listed: &[usize],
    ) -> Result<(), Report> {
      let alphabet = Alphabet::default();
      let (partition, node_states) = fitch.into_marginal_sparse(graph)?;
      let schedule = GraphSchedule::new(graph)?;
      let expected = fitch_node_sequences(&partition, &schedule, &node_states, &NoopCancel)?;
      let states = PathStates::new(&partition, &schedule)?;
      for (key, fitch) in &expected {
        let sequence = &mark_unknown((**fitch).clone(), &partition.obs_nodes()[&key], &alphabet);
        let node = states.node(key);
        check_view(&node, sequence, ranges, listed, &format!("node {key}"));

        // Compare indexed ancestral range and point visitors directly against independent overrides replay.
        let mut replay = Vec::new();
        node.for_each_ancestral_replay(ranges, &mut |pos, ch| replay.push((pos, ch)));
        let mut indexed_ranges = Vec::new();
        node.for_each_ancestral_state(ranges, &mut |pos, ch| indexed_ranges.push((pos, ch)));
        assert_eq!(
          indexed_ranges, replay,
          "ancestral range mismatch vs replay at node {key} over {ranges:?}"
        );
        let points: Vec<usize> = replay.iter().map(|&(pos, _)| pos).collect();
        let mut indexed_points = Vec::new();
        node.for_each_ancestral_point(&points, &mut |pos, ch| indexed_points.push((pos, ch)));
        assert_eq!(
          indexed_points, replay,
          "ancestral point mismatch vs replay at node {key} over {points:?}"
        );
      }
      Ok(())
    }

    fn check_view(node: &dyn NodeSeq, sequence: &Seq, ranges: &[(usize, usize)], listed: &[usize], name: &str) {
      let alphabet = Alphabet::default();
      assert_eq!(
        count_states(&alphabet, sequence, ranges, listed),
        node.count_states(&alphabet, ranges, listed).unwrap(),
        "counts of {name} over {ranges:?} without {listed:?}"
      );
      let mut visited: Vec<(usize, AsciiChar)> = Vec::new();
      node.for_each_state(ranges, &mut |pos, state| visited.push((pos, state)));
      let expected_visits = ranges
        .iter()
        .flat_map(|&(start, end)| start..end)
        .map(|pos| (pos, sequence[pos]))
        .collect_vec();
      assert_eq!(expected_visits, visited, "runs of {name} over {ranges:?}");
      let mut whole: Vec<AsciiChar> = Vec::new();
      node.for_each_state(&[(0, sequence.len())], &mut |_, state| whole.push(state));
      assert_eq!(sequence.as_slice(), whole.as_slice(), "states of {name}");
    }
  }
}
