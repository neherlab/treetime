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
    use crate::seq::alignment::NodeSeqInput;
    use crate::seq::mutation::Sub;
    use eyre::Report;
    use itertools::Itertools;
    use pretty_assertions::assert_eq;
    use treetime_graph::key_map::NodeMap;
    use treetime_primitives::Seq;

    pub(super) fn check_every_move(seqs: &[Seq]) -> Result<(), Report> {
      let alphabet = Alphabet::default();
      let Samples { reference, queries, .. } = Samples::encode(
        seqs.iter().enumerate().map(|(index, seq)| Ok((index.to_string(), seq))),
        &alphabet,
        &NoopCancel,
      )?;
      let phase = Phase::silent(&NoopCancel);
      let mut mat = Mat::new(reference.clone());
      for sample in 0..seqs.len() {
        place_samples(&mut mat, &queries, &[sample], 1, &phase, &mut BuildStats::default())?;
        assert_scores(&mat, &queries, "placement")?;
      }
      for node in mat.preorder().into_iter().rev() {
        spr_move(&mut mat, &queries, &reference, node, &mut SprStats::default())?;
        assert_scores(&mat, &queries, "SPR")?;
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
          center,
          &NoopCancel,
          &mut RebuildStats::default(),
        )?;
        assert_scores(&mat, &queries, "rebuild")?;
      }
      let mat = fitch_refresh(mat, &queries, &reference, &alphabet, &phase)?;
      let mut queries = queries;
      rebase_queries(&mut queries, &reference, mat.reference());
      let encoded = seqs
        .iter()
        .map(|seq| Query::from_seq(seq, mat.reference(), &alphabet))
        .collect_vec();
      assert_eq!(encoded, queries, "Fitch refresh: rebased queries");
      assert_scores(&mat, &queries, "Fitch refresh")?;
      let expected = fitch_score(&mat, seqs, &alphabet)?;
      assert_eq!(
        expected,
        mat.parsimony(),
        "Fitch refresh: Fitch score of the same alignment"
      );
      Ok(())
    }

    fn assert_scores(mat: &Mat, queries: &[Query], step: &str) -> Result<(), Report> {
      for (&leaf, &sample) in mat.samples() {
        let unexplained = mat.subs_to_query(&mat.node_state(leaf), &queries[sample])?;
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
