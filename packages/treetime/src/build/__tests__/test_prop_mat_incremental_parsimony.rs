#[cfg(test)]
mod tests {
  use proptest::prelude::{ProptestConfig, proptest};
  use proptest::test_runner::RngSeed;

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 100,
      rng_seed: RngSeed::Fixed(20_261_210),
      ..ProptestConfig::default()
    })]

    #[test]
    fn test_prop_score_after_every_move_matches_recount(seqs in generators::gen_alignment()) {
      helpers::check_every_move(&seqs).unwrap();
    }

    #[test]
    fn test_prop_profiled_score_monotone_and_exact_after_every_move(seqs in generators::gen_alignment()) {
      helpers::check_every_profiled_move(&seqs).unwrap();
    }
  }

  mod generators {
    use proptest::prelude::{Just, Strategy, prop, prop_oneof};
    use treetime_primitives::{AsciiChar, Seq};

    pub(super) fn gen_alignment() -> impl Strategy<Value = Vec<Seq>> {
      (4_usize..=12, 6_usize..=24)
        .prop_flat_map(|(n_samples, length)| {
          prop::collection::vec(prop::collection::vec(gen_state(), length), n_samples)
        })
        .prop_map(|rows| rows.into_iter().map(|row| row.into_iter().collect()).collect())
    }

    fn gen_state() -> impl Strategy<Value = AsciiChar> {
      let state = |byte: u8| Just(AsciiChar::from_byte_unchecked(byte));
      prop_oneof![
        20 => state(b'A'),
        20 => state(b'C'),
        20 => state(b'G'),
        20 => state(b'T'),
        8 => state(b'N'),
        6 => state(b'-'),
        3 => state(b'R'),
        3 => state(b'Y'),
      ]
    }
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::build::costs::{ProfiledCosts, RateModel};
    use crate::build::counts::{ColumnAssignment, collect_mat_mutation_stats};
    use crate::build::mat::Mat;
    use crate::build::monitor::Phase;
    use crate::build::pipeline::{BuildStats, BuiltMat, mat_to_tree, place_samples, rebase_queries};
    use crate::build::query::Query;
    use crate::build::rebuild::{RebuildParams, RebuildStats, rebuild_at};
    use crate::build::refresh::fitch_refresh;
    use crate::build::samples::Samples;
    use crate::build::spr::{SprStats, spr_move};
    use crate::cancel::NoopCancel;
    use crate::partition::fitch::passes::create_fitch_partition;
    use crate::partition::resolve::{PartitionLayout, PartitionOrigin};
    use crate::progress::NoopProgress;
    use crate::seq::alignment::NodeSeqInput;
    use crate::seq::mutation::Sub;
    use eyre::Report;
    use itertools::Itertools;
    use pretty_assertions::assert_eq;
    use treetime_graph::key_map::NodeMap;
    use treetime_primitives::Seq;

    pub(super) fn check_every_move(seqs: &[Seq]) -> Result<(), Report> {
      let alphabet = Alphabet::default();
      let uniform = ProfiledCosts::uniform();
      let Samples { reference, queries, .. } = Samples::encode(
        seqs.iter().enumerate().map(|(index, seq)| Ok((index.to_string(), seq))),
        &alphabet,
        &NoopCancel,
      )?;
      let phase = Phase::silent(&NoopCancel);
      let mut mat = Mat::new(reference.clone());
      for sample in 0..seqs.len() {
        place_samples(
          &mut mat,
          &queries,
          &[sample],
          1,
          &uniform,
          &phase,
          &mut BuildStats::default(),
        )?;
        assert_scores(&mat, &queries, &uniform, "placement")?;
      }
      for node in mat.preorder().into_iter().rev() {
        spr_move(&mut mat, &queries, &reference, node, &uniform, &mut SprStats::default())?;
        assert_scores(&mat, &queries, &uniform, "SPR")?;
      }
      let rebuild = RebuildParams {
        radius: 3,
        max_leaves: 24,
        orders: 4,
        seed: 1,
      };
      for center in mat.preorder() {
        rebuild_at(
          &mut mat,
          &queries,
          &reference,
          &rebuild,
          &uniform,
          center,
          &NoopCancel,
          &mut RebuildStats::default(),
        )?;
        assert_scores(&mat, &queries, &uniform, "rebuild")?;
      }
      let mat = fitch_refresh(mat, &queries, &reference, &alphabet, &phase)?;
      let mut queries = queries;
      rebase_queries(&mut queries, &reference, mat.reference());
      let encoded = seqs
        .iter()
        .map(|seq| Query::from_seq(seq, mat.reference(), &alphabet))
        .collect_vec();
      assert_eq!(encoded, queries, "Fitch refresh: rebased queries");
      assert_scores(&mat, &queries, &uniform, "Fitch refresh")?;
      let expected = fitch_score(&mat, seqs, &alphabet)?;
      assert_eq!(
        expected,
        mat.parsimony(),
        "Fitch refresh: Fitch score of the same alignment"
      );
      Ok(())
    }

    pub(super) fn check_every_profiled_move(seqs: &[Seq]) -> Result<(), Report> {
      let alphabet = Alphabet::default();
      let uniform = ProfiledCosts::uniform();
      let Samples { reference, mut queries, .. } = Samples::encode(
        seqs.iter().enumerate().map(|(index, seq)| Ok((index.to_string(), seq))),
        &alphabet,
        &NoopCancel,
      )?;
      let phase = Phase::silent(&NoopCancel);
      let mut mat = Mat::new(reference.clone());
      let order: Vec<usize> = (0..seqs.len()).collect();
      place_samples(
        &mut mat,
        &queries,
        &order,
        1,
        &uniform,
        &phase,
        &mut BuildStats::default(),
      )?;
      let mat = fitch_refresh(mat, &queries, &reference, &alphabet, &phase)?;
      rebase_queries(&mut queries, &reference, mat.reference());
      let frame = mat.reference().clone();

      // Compile multi-partition directed costs with a designated hypervariable partition.
      let len = frame.len();
      let layouts = vec![
        PartitionLayout {
          number: 1,
          name: Some("even".to_owned()),
          alignment: 1,
          columns: (0..len).filter(|c| c % 2 == 0 && *c >= 2).collect(),
          origin: PartitionOrigin::default(),
        },
        PartitionLayout {
          number: 2,
          name: Some("odd".to_owned()),
          alignment: 1,
          columns: (0..len).filter(|c| c % 2 == 1 && *c >= 2).collect(),
          origin: PartitionOrigin::default(),
        },
        PartitionLayout {
          number: 3,
          name: Some("hyper".to_owned()),
          alignment: 1,
          columns: (0..2.min(len)).collect(),
          origin: PartitionOrigin::default(),
        },
      ];
      let assign = ColumnAssignment::from_layouts(len, &layouts)?;
      let stats = collect_mat_mutation_stats(&mat, &alphabet, &assign, None)?;
      let costs = ProfiledCosts::compile(&stats, &alphabet, &assign, Some(2), RateModel::Directed, 1, &NoopProgress)?;

      let mut mat = mat;
      for node in mat.preorder().into_iter().rev() {
        let before = (costs.tree_score(&mat), mat.parsimony());
        let mut spr_stats = SprStats::default();
        spr_move(&mut mat, &queries, &frame, node, &costs, &mut spr_stats)?;
        let after = (costs.tree_score(&mat), mat.parsimony());
        assert!(after <= before, "profiled SPR raised objective: {before:?} -> {after:?}");
        if spr_stats.moves > 0 {
          assert!(after < before, "accepted profiled SPR did not strictly lower objective: {before:?} -> {after:?}");
          assert_eq!(before.0 - after.0, spr_stats.score_gain, "profiled SPR score_gain mismatch");
        } else {
          assert_eq!(after, before, "rejected profiled SPR altered objective");
        }
        assert_scores(&mat, &queries, &costs, "profiled SPR")?;
      }

      let rebuild = RebuildParams {
        radius: 3,
        max_leaves: 24,
        orders: 4,
        seed: 1,
      };
      for center in mat.preorder() {
        let before = (costs.tree_score(&mat), mat.parsimony());
        let mut rstats = RebuildStats::default();
        rebuild_at(&mut mat, &queries, &frame, &rebuild, &costs, center, &NoopCancel, &mut rstats)?;
        let after = (costs.tree_score(&mat), mat.parsimony());
        assert!(after <= before, "profiled rebuild raised objective: {before:?} -> {after:?}");
        if rstats.improved > 0 {
          assert!(
            after < before,
            "accepted profiled rebuild did not strictly lower objective: {before:?} -> {after:?}"
          );
          assert_eq!(before.0 - after.0, rstats.score_gain, "profiled rebuild score_gain mismatch");
        } else {
          assert_eq!(after, before, "rejected profiled rebuild altered objective");
        }
        assert_scores(&mat, &queries, &costs, "profiled rebuild")?;
      }
      Ok(())
    }

    fn assert_scores(mat: &Mat, queries: &[Query], costs: &ProfiledCosts, step: &str) -> Result<(), Report> {
      for (&leaf, &sample) in mat.samples() {
        let unexplained = mat.subs_to_query(&mat.node_state(leaf), &queries[sample], costs)?;
        let expected: Vec<Sub> = vec![];
        assert_eq!(expected, unexplained, "{step}: sample {sample}");
      }
      assert_eq!(recount(mat), mat.parsimony(), "{step}: recount from the node states");
      Ok(())
    }

    fn recount(mat: &Mat) -> usize {
      mat
        .preorder()
        .into_iter()
        .filter_map(|node| {
          let (parent, _) = mat.parent(node)?;
          Some(mat.relative_state(&mat.node_state(node), &mat.node_state(parent)).len())
        })
        .sum()
    }

    fn fitch_score(mat: &Mat, seqs: &[Seq], alphabet: &Alphabet) -> Result<usize, Report> {
      let names = (0..seqs.len()).map(|sample| format!("s{sample}")).collect_vec();
      let built = BuiltMat {
        mat: mat.clone(),
        stats: BuildStats::default(),
        samples: Samples {
          names: names.clone(),
          alphabet: Box::new(alphabet.clone()),
          reference: mat.reference().clone(),
          queries: vec![],
        },
        partitions: None,
      };
      let tree = mat_to_tree(built)?.tree;
      let inputs = tree
        .graph
        .get_leaves()
        .map(|leaf| {
          let name = tree.names[leaf.key()].to_owned();
          let sample = names.iter().position(|other| *other == name).unwrap();
          let seq = seqs[sample]
            .as_slice()
            .iter()
            .map(|&state| {
              if alphabet.is_gap(state) {
                alphabet.unknown()
              } else {
                state
              }
            })
            .collect();
          let input = NodeSeqInput { name, seq: Some(seq) };
          (leaf.key(), input)
        })
        .collect::<NodeMap<_>>();
      let fitch = create_fitch_partition(&tree.graph, alphabet.clone(), inputs, &NoopCancel)?;
      Ok(fitch.edges.iter().map(|(_, obs)| obs.fitch_subs().len()).sum())
    }
  }
}
