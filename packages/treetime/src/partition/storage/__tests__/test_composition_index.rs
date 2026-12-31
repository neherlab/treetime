#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::fitch::partition::PartitionFitch;
  use crate::partition::fitch::passes::{create_fitch_partition, create_inherited_fitch_partition};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::partition::{FoldTolerance, PartitionMarginalSparse};
  use crate::partition::marginal::sparse::path_states::{
    NodeSeq, PathStates, RecordedCountQuery, count_states, trace_count_queries,
  };
  use crate::partition::marginal::sparse::reconstruct::mark_unknown;
  use crate::partition::marginal::sparse::placement::Lengths;
  use crate::partition::marginal::sparse::regraft::{Move, MoveBatch};
  use crate::partition::marginal::sparse::reroot::reroot_sparse;
  use crate::partition::marginal::sparse::rounds::{Refined, RoundSettings};
  use crate::partition::storage::composition_index::{CompositionIndex, CompositionMode};
  use crate::partition::storage::observation_ranges::ObservationRanges;
  use crate::partition::storage::sparse::{INLINE_STATES, SparseEdgeObs, SparseNodeObs};
  use crate::reroot::find_root::EdgePoint;
  use crate::reroot::orchestrate::{RerootTopologyParams, apply_root_at_edge};
  use crate::reroot::placement::Placement;
  use crate::seq::alignment::NodeSeqInput;
  use crate::seq::gap_fill::{GapFill, apply_gap_fill};
  use crate::seq::indel::{InDel, InDelKind};
  use crate::seq::mutation::Sub;
  use crate::test_utils::{
    BuiltPartitions, built_partitions, find_edge_key, fitch_node_sequences, gen_alignment_with_indels, nuc_records,
    run_sparse_marginal_with_total_length,
  };
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use proptest::prelude::{ProptestConfig, prop, proptest};
  use proptest::test_runner::RngSeed;
  use rand::RngExt;
  use smallvec::SmallVec;
  use std::hint::black_box;
  use std::sync::Arc;
  use std::time::Instant;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::{EdgeMap, NodeMap};
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_graph::scope::{EdgeScopes, Inheritance, SiteScope};
  use treetime_graph::split_fraction::SplitFraction;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::{AsciiChar, Seq};
  use treetime_utils::cast::{ToF64Exact, f64_to_usize_saturating};
  use treetime_utils::interval::range_union::range_union;
  use treetime_utils::sync::random::get_random_number_generator;

  fn query_path_states(
    states: &PathStates<'_>,
    alphabet: &Alphabet,
    key: GraphNodeKey,
    mode: CompositionMode,
    ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> SmallVec<[usize; INLINE_STATES]> {
    states.node(key).count_legacy(alphabet, mode, ranges, listed)
  }

  fn materialize_mode(
    states: &PathStates<'_>,
    key: GraphNodeKey,
    mode: CompositionMode,
    length: usize,
  ) -> Seq {
    if length == 0 {
      return Seq::default();
    }
    let mut seq_vec = Vec::with_capacity(length);
    match mode {
      CompositionMode::States => {
        states
          .node(key)
          .for_each_state(&[(0, length)], &mut |_, state| seq_vec.push(state));
      },
      CompositionMode::Ancestral => {
        states
          .node(key)
          .for_each_ancestral_state(&[(0, length)], &mut |_, state| seq_vec.push(state));
      },
      CompositionMode::Reference => {
        // Reference is checked against PathStates directly; materialize via single-site counts below.
      },
    }
    Seq::from_iter(seq_vec)
  }

  fn assert_all_modes_match(
    partition: &PartitionMarginalSparse,
    schedule: &GraphSchedule<'_>,
    ranges_list: &[Vec<(usize, usize)>],
    listed_list: &[Vec<usize>],
  ) -> Result<(), Report> {
    let states = PathStates::new(partition, schedule)?;
    let index = CompositionIndex::new(partition, schedule)?;
    let alphabet = &partition.alphabet;
    for &key in schedule.preorder() {
      for mode in [
        CompositionMode::States,
        CompositionMode::Reference,
        CompositionMode::Ancestral,
      ] {
        let materialized = (partition.obs_nodes().contains_key(key) && mode != CompositionMode::Reference)
          .then(|| materialize_mode(&states, key, mode, partition.length));
        for ranges in ranges_list {
          for listed in listed_list {
            let expected = query_path_states(&states, alphabet, key, mode, ranges, listed);
            let actual = index.count_ranges(key, mode, ranges, listed)?;
            assert_eq!(
              actual, expected,
              "mismatch at node {key}, mode {mode:?}, ranges {ranges:?}, listed {listed:?}"
            );
            if let Some(seq) = &materialized {
              let normalized = range_union(&[ranges.iter().copied().filter(|&(s, e)| s < e).collect()]);
              let oracle = count_states(alphabet, seq, &normalized, listed);
              assert_eq!(
                actual, oracle,
                "oracle mismatch at node {key}, mode {mode:?}, ranges {ranges:?}, listed {listed:?}"
              );
            }
          }
        }
      }
    }
    Ok(())
  }

  #[test]
  fn test_proposal_worked_example() -> Result<(), Report> {
    let NwkParse { graph, .. } = nwk_read(&b"(child)root;"[..])?;
    let schedule = GraphSchedule::new(&graph)?;
    let root = schedule.preorder()[0];
    let child = schedule.preorder()[1];
    let edge = schedule.children(root)[0].1;
    let alphabet = Alphabet::default();
    let root_seq = Seq::try_from_str("ACGT")?;

    let mut obs_nodes = NodeMap::new();
    obs_nodes.insert(root, SparseNodeObs::new(&root_seq, &alphabet));
    let mut child_obs = SparseNodeObs::empty(&alphabet);
    child_obs.ranges = ObservationRanges::new(vec![(3, 4)], vec![(1, 3)]);
    obs_nodes.insert(child, child_obs);

    let mut obs_edges = EdgeMap::new();
    obs_edges.insert(
      edge,
      SparseEdgeObs::new(
        vec![Sub::new(AsciiChar::try_new(b'C')?, 1_usize, AsciiChar::try_new(b'T')?)?],
        vec![InDel {
          range: (1, 3),
          seq: Seq::try_from_str("TG")?,
          kind: InDelKind::Deletion,
          split_from: None,
        }],
      ),
    );

    let partition = PartitionMarginalSparse::new(
      alphabet,
      4,
      root_seq,
      obs_nodes,
      obs_edges,
      Inheritance::ALL,
    );
    let index = CompositionIndex::new(&partition, &schedule)?;
    assert_eq!(index.length(), 4);
    assert_eq!(index.n_states(), 4);
    let view = index.node(child);

    assert_eq!(view.count_interval(CompositionMode::States, 0, 4)?.as_slice(), &[1, 0, 0, 0]);
    assert_eq!(
      view.count_interval(CompositionMode::Reference, 0, 4)?.as_slice(),
      &[1, 0, 0, 1]
    );
    assert_eq!(
      view.count_interval(CompositionMode::Ancestral, 0, 4)?.as_slice(),
      &[1, 0, 1, 2]
    );

    // Excluding position 1 removes one T only from Ancestral.
    assert_eq!(view.count_states(&[(0, 4)], &[1])?.as_slice(), &[1, 0, 0, 0]);
    assert_eq!(
      view.count_reference_states(&[(0, 4)], &[1])?.as_slice(),
      &[1, 0, 0, 1]
    );
    assert_eq!(
      view.count_ancestral_states(&[(0, 4)], &[1])?.as_slice(),
      &[1, 0, 1, 1]
    );

    // Check bounds errors.
    drop(index.count_interval(child, CompositionMode::States, 0, 5).unwrap_err());
    drop(
      index
        .count_ranges(child, CompositionMode::States, &[(0, 5)], &[])
        .unwrap_err(),
    );
    // Empty/inverted intervals return zeros.
    assert_eq!(view.count_interval(CompositionMode::States, 2, 2)?.as_slice(), &[0, 0, 0, 0]);
    assert_eq!(view.count_interval(CompositionMode::States, 3, 1)?.as_slice(), &[0, 0, 0, 0]);
    // All-listed group returns zeros.
    assert_eq!(
      view.count_ancestral_states(&[(0, 4)], &[0, 1, 2, 3])?.as_slice(),
      &[0, 0, 0, 0]
    );

    assert_all_modes_match(
      &partition,
      &schedule,
      &[vec![(0, 4)], vec![(0, 2), (2, 4)], vec![(1, 3)], vec![(0, 3), (1, 4)]],
      &[vec![], vec![1], vec![0, 1, 2, 3]],
    )
  }

  #[test]
  fn test_block_boundaries_and_additivity() -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let bases = b"ACGTN-";
    for length in [0_usize, 1, 63, 64, 65, 127, 128, 129, 200] {
      let NwkParse { graph, .. } = nwk_read(&b"((a,b)ab,c)root;"[..])?;
      let schedule = GraphSchedule::new(&graph)?;
      let root = schedule.preorder()[0];
      let ab = schedule.children(root)[0].0;
      let edge_ab = schedule.children(root)[0].1;
      let a = schedule.children(ab)[0].0;
      let edge_a = schedule.children(ab)[0].1;
      let b = schedule.children(ab)[1].0;
      let edge_b = schedule.children(ab)[1].1;
      let c = schedule.children(root)[1].0;
      let edge_c = schedule.children(root)[1].1;

      let root_seq: Seq = (0..length)
        .map(|i| AsciiChar::try_new(bases[i % bases.len()]).unwrap())
        .collect();
      let mut obs_nodes = NodeMap::new();
      for &k in &[root, ab, a, b, c] {
        obs_nodes.insert(k, SparseNodeObs::new(&root_seq, &alphabet));
      }
      if length >= 10 {
        obs_nodes.get_mut(a).unwrap().ranges = ObservationRanges::new(vec![(1, 5), (length - 4, length)], vec![]);
      }
      if length >= 70 {
        obs_nodes.get_mut(ab).unwrap().ranges = ObservationRanges::new(vec![(60, 68)], vec![]);
      }

      let mut obs_edges = EdgeMap::new();
      obs_edges.insert(edge_ab, SparseEdgeObs::default());
      obs_edges.insert(edge_a, SparseEdgeObs::default());
      obs_edges.insert(edge_b, SparseEdgeObs::default());
      obs_edges.insert(edge_c, SparseEdgeObs::default());

      if length >= 130 {
        // Long unaligned deletion + short insertion + subs across block boundaries.
        let del_seq: Seq = (0..70)
          .map(|i| AsciiChar::try_new(b"TGCA"[i % 4]).unwrap())
          .collect();
        let ins_seq: Seq = (0..17)
          .map(|i| AsciiChar::try_new(b"CCGA"[i % 4]).unwrap())
          .collect();
        obs_edges.insert(
          edge_ab,
          SparseEdgeObs::new(
            vec![
              Sub::new(AsciiChar::try_new(b'A')?, 0_usize, AsciiChar::try_new(b'T')?)?,
              Sub::new(AsciiChar::try_new(b'A')?, 63_usize, AsciiChar::try_new(b'G')?)?,
              Sub::new(AsciiChar::try_new(b'A')?, 64_usize, AsciiChar::try_new(b'C')?)?,
              Sub::new(AsciiChar::try_new(b'A')?, 128_usize, AsciiChar::try_new(b'A')?)?,
            ],
            vec![
              InDel {
                range: (3, 73),
                seq: del_seq,
                kind: InDelKind::Deletion,
                split_from: None,
              },
              InDel {
                range: (112, 129),
                seq: ins_seq,
                kind: InDelKind::Insertion,
                split_from: None,
              },
            ],
          ),
        );
        // Overlapping indels on child edge (last covering indel wins) + reversion sub.
        obs_edges.insert(
          edge_b,
          SparseEdgeObs::new(
            vec![Sub::new(AsciiChar::try_new(b'T')?, 0_usize, AsciiChar::try_new(b'A')?)?],
            vec![
              InDel {
                range: (60, 126),
                seq: Seq::from_iter(std::iter::repeat_n(AsciiChar::try_new(b'G')?, 66)),
                kind: InDelKind::Insertion,
                split_from: None,
              },
              InDel {
                range: (64, 70),
                seq: Seq::try_from_str("CCCCCC")?,
                kind: InDelKind::Deletion,
                split_from: None,
              },
            ],
          ),
        );
      }

      let partition = PartitionMarginalSparse::new(
        alphabet.clone(),
        length,
        root_seq,
        obs_nodes,
        obs_edges,
        Inheritance::ALL,
      );

      let mut ranges_list = vec![vec![]];
      if length > 0 {
        ranges_list.push(vec![(0, length)]);
      }
      let mut listed_list = vec![vec![]];
      if length > 0 {
        let mid = length.div_euclid(2);
        if mid > 0 {
          ranges_list.push(vec![(0, mid)]);
        }
        ranges_list.push(vec![(mid, length)]);
        ranges_list.push(vec![(0, 1), (length - 1, length)]);
        listed_list.push(vec![0, mid.min(length - 1), length - 1].into_iter().dedup().collect());
      }
      if length >= 65 {
        ranges_list.push(vec![(0, 63), (64, 65)]);
        ranges_list.push(vec![(1, 64), (64, length)]);
        listed_list.push(vec![0, 63, 64]);
      }

      assert_all_modes_match(&partition, &schedule, &ranges_list, &listed_list)?;

      // Verify additivity under arbitrary interval splits.
      let index = CompositionIndex::new(&partition, &schedule)?;
      if length >= 4 {
        let cuts = [0, 1, 63.min(length), 64.min(length), 65.min(length), length]
          .into_iter()
          .sorted_unstable()
          .dedup()
          .collect_vec();
        for &k in &[root, ab, a, b, c] {
          for mode in [
            CompositionMode::States,
            CompositionMode::Reference,
            CompositionMode::Ancestral,
          ] {
            let whole = index.count_interval(k, mode, 0, length)?;
            let mut sum = [0_usize; 4];
            for &[s, e] in cuts.array_windows() {
              let part = index.count_interval(k, mode, s, e)?;
              for (dst, src) in sum.iter_mut().zip(part) {
                *dst += src;
              }
            }
            assert_eq!(sum.as_slice(), whole.as_slice(), "additivity failed at length {length}, node {k}, mode {mode:?}");
          }
        }
      }
    }
    Ok(())
  }

  #[test]
  fn test_gapped_root_competing_sources_and_eligibility_hole() -> Result<(), Report> {
    // Root is gapped over [0, 160). Two children insert different long strings; a third sibling inherits root's
    // selected source; a child with a substitution at pos 70 (even matching a root/source letter) claims eligibility at
    // pos 70 so neither root source nor a lower source overrides pos 70.
    let NwkParse { graph, .. } = nwk_read(&b"((c1,c2)left,((g1)mid,sib)right)root;"[..])?;
    let schedule = GraphSchedule::new(&graph)?;
    let length = 160_usize;
    let alphabet = Alphabet::default();
    let root_seq = Seq::from_iter(std::iter::repeat_n(alphabet.gap(), length));

    let find_node = |idx: usize| schedule.preorder()[idx];
    let root = find_node(0);
    let left = schedule.children(root)[0].0;
    let edge_left = schedule.children(root)[0].1;
    let c1 = schedule.children(left)[0].0;
    let edge_c1 = schedule.children(left)[0].1;
    let c2 = schedule.children(left)[1].0;
    let edge_c2 = schedule.children(left)[1].1;
    let right = schedule.children(root)[1].0;
    let edge_right = schedule.children(root)[1].1;
    let mid = schedule.children(right)[0].0;
    let edge_mid = schedule.children(right)[0].1;
    let g1 = schedule.children(mid)[0].0;
    let edge_g1 = schedule.children(mid)[0].1;
    let sib = schedule.children(right)[1].0;
    let edge_sib = schedule.children(right)[1].1;

    let mut obs_nodes = NodeMap::new();
    for &k in &[root, left, c1, c2, right, mid, g1, sib] {
      let mut obs = SparseNodeObs::new(&root_seq, &alphabet);
      if k == root || k == left || k == right || k == mid || k == sib {
        obs.ranges = ObservationRanges::new(vec![], vec![(0, length)]);
      } else {
        obs.ranges = ObservationRanges::new(vec![], vec![]);
      }
      obs_nodes.insert(k, obs);
    }
    // Unknown mask on mid must NOT consume eligibility.
    obs_nodes.get_mut(mid).unwrap().ranges = ObservationRanges::new(vec![(10, 80)], vec![(0, length)]);

    let mut obs_edges = EdgeMap::new();
    for &e in &[edge_left, edge_c1, edge_c2, edge_right, edge_mid, edge_g1, edge_sib] {
      obs_edges.insert(e, SparseEdgeObs::default());
    }
    // Competing long insertions (> 64 bp) on c1 and c2.
    obs_edges.insert(
      edge_c1,
      SparseEdgeObs::new(
        vec![],
        vec![InDel {
          range: (0, 120),
          seq: Seq::from_iter(std::iter::repeat_n(AsciiChar::try_new(b'A')?, 120)),
          kind: InDelKind::Insertion,
          split_from: None,
        }],
      ),
    );
    obs_edges.insert(
      edge_c2,
      SparseEdgeObs::new(
        vec![],
        vec![InDel {
          range: (40, 160),
          seq: Seq::from_iter(std::iter::repeat_n(AsciiChar::try_new(b'C')?, 120)),
          kind: InDelKind::Insertion,
          split_from: None,
        }],
      ),
    );
    // Substitution on edge_right at pos 70 claims eligibility on [70, 71), blocking root/mid sources at pos 70.
    obs_edges.insert(
      edge_right,
      SparseEdgeObs::new(
        vec![Sub::new(AsciiChar::try_new(b'A')?, 70_usize, AsciiChar::try_new(b'G')?)?],
        vec![],
      ),
    );
    // Descendant insertion below mid covering [50, 140) with T: overrides root source on [50, 70) and [71, 140)
    // at mid, but NOT at pos 70!
    obs_edges.insert(
      edge_g1,
      SparseEdgeObs::new(
        vec![],
        vec![InDel {
          range: (50, 140),
          seq: Seq::from_iter(std::iter::repeat_n(AsciiChar::try_new(b'T')?, 90)),
          kind: InDelKind::Insertion,
          split_from: None,
        }],
      ),
    );

    let partition = PartitionMarginalSparse::new(
      alphabet,
      length,
      root_seq,
      obs_nodes,
      obs_edges,
      Inheritance::ALL,
    );

    assert_all_modes_match(
      &partition,
      &schedule,
      &[
        vec![(0, length)],
        vec![(0, 50)],
        vec![(50, 75)],
        vec![(63, 72)],
        vec![(0, 45), (65, 130), (140, 160)],
      ],
      &[vec![], vec![70], vec![0, 50, 64, 70, 120, 159]],
    )
  }

  #[test]
  fn test_amino_acid_alphabet_with_stop_and_no_stop() -> Result<(), Report> {
    let NwkParse { graph, names, .. } = nwk_read(&b"((s0,s1)i1,(s2,s3)i2)root;"[..])?;
    for name in [AlphabetName::Aa, AlphabetName::AaNoStop] {
      let alphabet = Alphabet::new(name)?;
      let canonical: Vec<AsciiChar> = alphabet.canonical().collect();
      let length = 150_usize;
      let mut inputs = NodeMap::new();
      let mut rng = get_random_number_generator(42);
      for leaf in graph.get_nodes().filter(|n| graph.is_leaf(n.key())) {
        let mut s: Vec<AsciiChar> = (0..length)
          .map(|i| canonical[(i * 7 + leaf.key().as_usize()) % canonical.len()])
          .collect();
        // Inject a long gap (> 64) on one leaf, unknowns, and substitutions.
        if &names[leaf.key()] == "s0" {
          s[10..95].fill(alphabet.gap());
        } else if &names[leaf.key()] == "s1" {
          s[50..70].fill(alphabet.unknown());
        } else if &names[leaf.key()] == "s2" {
          s[5..80].fill(alphabet.gap());
        }
        for _ in 0..10 {
          let pos = rng.random_range(0..length);
          s[pos] = canonical[rng.random_range(0..canonical.len())];
        }
        inputs.insert(
          leaf.key(),
          NodeSeqInput {
            name: names[leaf.key()].to_owned(),
            seq: Some(Seq::from_iter(s)),
          },
        );
      }
      let fitch = create_fitch_partition(&graph, alphabet, inputs, &NoopCancel)?;
      let (partition, _) = fitch.into_marginal_sparse(&graph)?;
      let schedule = GraphSchedule::new(&graph)?;
      assert_all_modes_match(
        &partition,
        &schedule,
        &[
          vec![(0, length)],
          vec![(0, 64)],
          vec![(64, length)],
          vec![(7, 98)],
          vec![(0, 15), (60, 72), (120, 150)],
        ],
        &[vec![], vec![0, 10, 63, 64, 94, 149]],
      )?;
    }
    Ok(())
  }

  #[test]
  fn test_restricted_inheritance_and_out_of_partition_nodes() -> Result<(), Report> {
    let NwkParse { graph, names, .. } = nwk_read(&b"((a,b)ab,(c,d)cd)root;"[..])?;
    let schedule = GraphSchedule::new(&graph)?;
    let root = schedule.preorder()[0];
    let ab = schedule.children(root)[0].0;
    let cd = schedule.children(root)[1].0;
    let edge_ab = schedule.children(root)[0].1;

    // Segment 0 covers only the `ab` subtree; `cd`, `c`, `d` and `root` are outside segment 0.
    let mut scopes = EdgeScopes::new(1);
    for edge in graph.get_edges() {
      let k = edge.key();
      if k != edge_ab && graph.get_source_node_key(k)? == ab {
        scopes.set(k, 0, SiteScope::Full)?;
      }
    }
    let inheritance = Inheritance::segment(Arc::new(scopes), 0)?;
    let alphabet = Alphabet::default();
    let mut inputs = NodeMap::new();
    for leaf in graph.get_nodes().filter(|n| graph.is_leaf(n.key())) {
      let seq = match &names[leaf.key()] {
        "a" => Seq::try_from_str("ACGT----ACGTNNNN")?,
        "b" => Seq::try_from_str("ACGGACGTACGTACGT")?,
        _ => Seq::try_from_str("TTTTTTTTTTTTTTTT")?,
      };
      inputs.insert(
        leaf.key(),
        NodeSeqInput {
          name: names[leaf.key()].to_owned(),
          seq: Some(seq),
        },
      );
    }
    let fitch = create_inherited_fitch_partition(&graph, inheritance, alphabet, inputs, &NoopCancel)?;
    let (partition, _) = fitch.into_marginal_sparse(&graph)?;

    assert_all_modes_match(
      &partition,
      &schedule,
      &[vec![(0, 16)], vec![(0, 8), (12, 16)]],
      &[vec![], vec![2, 5, 13]],
    )?;
    // Explicitly confirm out-of-partition node `cd` returns zeros.
    let index = CompositionIndex::new(&partition, &schedule)?;
    assert_eq!(
      index.count_interval(cd, CompositionMode::States, 0, 16)?.as_slice(),
      &[0, 0, 0, 0]
    );
    Ok(())
  }

  #[test]
  fn test_reroot_through_indel_matches_path_states() -> Result<(), Report> {
    let NwkParse {
      mut graph,
      mut names,
      mut branch_lengths,
      ..
    } = nwk_read(&b"((a:0.1,b:0.1)ab:0.1,(c:0.1,d:0.1)cd:0.1)root;"[..])?;
    let alphabet = Alphabet::default();
    let mut inputs = NodeMap::new();
    let long_a = format!("ACGT{}TGCA", "A".repeat(80));
    let long_b = format!("ACGG{}TGCA", "A".repeat(80));
    let long_c = format!("ACGT{}TGCA", "-".repeat(80));
    let long_d = format!("ACGT{}TGCA", "-".repeat(80));
    for leaf in graph.get_nodes().filter(|n| graph.is_leaf(n.key())) {
      let s = match &names[leaf.key()] {
        "a" => &long_a,
        "b" => &long_b,
        "c" => &long_c,
        _ => &long_d,
      };
      inputs.insert(
        leaf.key(),
        NodeSeqInput {
          name: names[leaf.key()].to_owned(),
          seq: Some(Seq::try_from_str(s)?),
        },
      );
    }
    let fitch = create_fitch_partition(&graph, alphabet, inputs, &NoopCancel)?;
    let (partition, node_states) = fitch.into_marginal_sparse(&graph)?;
    let recon = SparseReconstruction::seeded(partition, jc69(JC69Params::default())?, node_states);
    let edge_ab_a = find_edge_key(&graph, &names, "ab", "a").unwrap();
    let changes = apply_root_at_edge(
      &mut graph,
      Some(EdgePoint {
        edge: edge_ab_a,
        split: SplitFraction::new(0.5)?,
      }),
      Placement::EdgeEndBand,
      RerootTopologyParams::default(),
      &mut branch_lengths,
      None,
      |_| true,
      &mut names,
    )?;
    let rerooted = reroot_sparse(vec![recon], &graph, &changes)?;
    let schedule = GraphSchedule::new(&graph)?;
    let length = rerooted[0].partition.length;
    assert_all_modes_match(
      &rerooted[0].partition,
      &schedule,
      &[vec![(0, length)], vec![(0, 64)], vec![(4, 84)], vec![(0, 10), (60, 88)]],
      &[vec![], vec![3, 4, 63, 64, 83]],
    )
  }

  #[test]
  fn test_indel_width_scaling_and_tree_depth_invariance() -> Result<(), Report> {
    let alphabet = Alphabet::default();
    for width in [100_usize, 10_000, 1_000_000] {
      let length = width + 8;
      let NwkParse { graph, .. } = nwk_read(&b"((a,b)ab,(c,d)cd)root;"[..])?;
      let schedule = GraphSchedule::new(&graph)?;
      let root = schedule.preorder()[0];
      let ab = schedule.children(root)[0].0;
      let edge_ab = schedule.children(root)[0].1;
      let a = schedule.children(ab)[0].0;
      let edge_a = schedule.children(ab)[0].1;
      let b = schedule.children(ab)[1].0;
      let edge_b = schedule.children(ab)[1].1;
      let cd = schedule.children(root)[1].0;
      let edge_cd = schedule.children(root)[1].1;
      let c = schedule.children(cd)[0].0;
      let edge_c = schedule.children(cd)[0].1;
      let d = schedule.children(cd)[1].0;
      let edge_d = schedule.children(cd)[1].1;

      let pattern = b"ACGT";
      let root_seq: Seq = (0..length)
        .map(|i| AsciiChar::try_new(pattern[i % 4]).unwrap())
        .collect();
      let del_seq: Seq = root_seq.as_slice()[4..4 + width].into();
      let mut obs_nodes = NodeMap::new();
      for &k in &[root, ab, a, b, cd, c, d] {
        obs_nodes.insert(k, SparseNodeObs::empty(&alphabet));
      }
      obs_nodes.get_mut(cd).unwrap().ranges = ObservationRanges::new(vec![], vec![(4, 4 + width)]);
      obs_nodes.get_mut(c).unwrap().ranges =
        ObservationRanges::new(vec![(4, 4 + width.div_euclid(2))], vec![(4, 4 + width)]);
      let mut obs_edges = EdgeMap::new();
      for &e in &[edge_ab, edge_a, edge_b, edge_cd, edge_c, edge_d] {
        obs_edges.insert(e, SparseEdgeObs::default());
      }
      obs_edges.insert(
        edge_cd,
        SparseEdgeObs::new(
          vec![Sub::new(AsciiChar::try_new(b'A')?, 0_usize, AsciiChar::try_new(b'T')?)?],
          vec![InDel {
            range: (4, 4 + width),
            seq: del_seq,
            kind: InDelKind::Deletion,
            split_from: None,
          }],
        ),
      );
      let partition = PartitionMarginalSparse::new(
        alphabet.clone(),
        length,
        root_seq,
        obs_nodes,
        obs_edges,
        Inheritance::ALL,
      );
      let index = CompositionIndex::new(&partition, &schedule)?;
      let stats = index.stats();
      let unique_tree_nodes = stats.unique_branches
        + stats.unique_leaves
        + stats.unique_literal_slices
        + stats.unique_fills
        + stats.unique_empties;

      // Verify exact counts at fixed boundaries with sparse exclusions.
      let quarter = width.div_euclid(4);
      assert_eq!(
        index.count_interval(cd, CompositionMode::States, 0, length)?.as_slice(),
        &[1, 2, 2, 3]
      );
      assert_eq!(
        index.count_interval(cd, CompositionMode::Ancestral, 0, length)?.as_slice(),
        &[1 + quarter, 2 + quarter, 2 + quarter, 3 + quarter]
      );
      assert_eq!(
        index
          .count_ranges(cd, CompositionMode::Ancestral, &[(4, 4 + width)], &[4, 5, 4 + width - 1])?
          .as_slice(),
        &[quarter - 1, quarter - 1, quarter, quarter - 1]
      );
      // Bounded tree size: O(height), never O(width).
      assert!(
        unique_tree_nodes <= 12 * (stats.height + 2),
        "tree nodes {unique_tree_nodes} grew super-logarithmically for width {width} (height {})",
        stats.height
      );
    }

    // Vary tree depth with identical queried content and verify exact agreement.
    let length = 500_usize;
    let pattern = b"ACGT";
    let root_seq: Seq = (0..length)
      .map(|i| AsciiChar::try_new(pattern[i % 4]).unwrap())
      .collect();
    for depth in [4_usize, 32, 128] {
      let mut nwk = String::from("leaf");
      for i in 0..depth {
        nwk = format!("({nwk},sib{i})n{i}");
      }
      nwk.push(';');
      let NwkParse { graph, names, .. } = nwk_read(nwk.as_bytes())?;
      let schedule = GraphSchedule::new(&graph)?;
      let mut obs_nodes = NodeMap::new();
      let mut obs_edges = EdgeMap::new();
      for &k in schedule.preorder() {
        obs_nodes.insert(k, SparseNodeObs::empty(&alphabet));
      }
      for e in graph.get_edges() {
        obs_edges.insert(e.key(), SparseEdgeObs::default());
      }
      // Put a single edit near the root and query the deepest leaf.
      let root = schedule.preorder()[0];
      let first_edge = schedule.children(root)[0].1;
      obs_edges.insert(
        first_edge,
        SparseEdgeObs::new(
          vec![Sub::new(AsciiChar::try_new(b'A')?, 0_usize, AsciiChar::try_new(b'G')?)?],
          vec![],
        ),
      );
      let leaf = graph.get_nodes().find(|n| &names[n.key()] == "leaf").unwrap().key();
      let partition = PartitionMarginalSparse::new(
        alphabet.clone(),
        length,
        root_seq.clone(),
        obs_nodes,
        obs_edges,
        Inheritance::ALL,
      );
      let states = PathStates::new(&partition, &schedule)?;
      let index = CompositionIndex::new(&partition, &schedule)?;
      for mode in [
        CompositionMode::States,
        CompositionMode::Reference,
        CompositionMode::Ancestral,
      ] {
        assert_eq!(
          index.count_ranges(leaf, mode, &[(0, length)], &[0, 63, 64, 499])?,
          query_path_states(&states, &alphabet, leaf, mode, &[(0, length)], &[0, 63, 64, 499]),
          "depth {depth} mismatch in mode {mode:?}"
        );
      }
    }
    Ok(())
  }

  proptest! {
    #![proptest_config(ProptestConfig {
      cases: 200,
      rng_seed: RngSeed::Fixed(20_261_230),
      ..ProptestConfig::default()
    })]

    #[test]
    fn test_prop_composition_index_matches_path_states_and_oracle(
      seqs in gen_alignment_with_indels(),
      ranges in prop::collection::vec((0.0..1.0_f64, 0.0..1.0_f64), 0..4),
      listed in prop::collection::vec(0.0..1.0_f64, 0..6),
    ) {
      check_prop_alignment(&seqs, &ranges, &listed).unwrap();
    }
  }

  fn check_prop_alignment(seqs: &[Seq], ranges: &[(f64, f64)], listed: &[f64]) -> Result<(), Report> {
    let names = (0..seqs.len()).map(|sample| format!("s{sample}")).collect_vec();
    let BuiltPartitions {
      tree,
      from_alignment,
      from_samples,
    } = built_partitions(&names, seqs)?;
    let length = seqs[0].len();
    let at = |fraction: f64| f64_to_usize_saturating((fraction * length.to_f64_exact()).floor()).min(length);
    let raw_ranges: Vec<(usize, usize)> = ranges
      .iter()
      .map(|&(a, b)| (at(a.min(b)), at(a.max(b))))
      .collect();
    let normalized_ranges = range_union(&[raw_ranges.iter().copied().filter(|&(s, e)| s < e).collect()]);
    let listed = listed
      .iter()
      .map(|&f| at(f).min(length.saturating_sub(1)))
      .sorted()
      .dedup()
      .collect_vec();
    check_fitch_partition(&tree.graph, from_alignment, &raw_ranges, &normalized_ranges, &listed)?;
    check_fitch_partition(&tree.graph, from_samples, &raw_ranges, &normalized_ranges, &listed)
  }

  fn check_fitch_partition(
    graph: &Graph,
    fitch: PartitionFitch,
    raw_ranges: &[(usize, usize)],
    normalized_ranges: &[(usize, usize)],
    listed: &[usize],
  ) -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let (partition, node_states) = fitch.into_marginal_sparse(graph)?;
    let schedule = GraphSchedule::new(graph)?;
    let expected_seqs = fitch_node_sequences(&partition, &schedule, &node_states, &NoopCancel)?;
    let states = PathStates::new(&partition, &schedule)?;
    let index = CompositionIndex::new(&partition, &schedule)?;

    for (key, fitch_seq) in &expected_seqs {
      let observed_seq = mark_unknown((**fitch_seq).clone(), &partition.obs_nodes()[&key], &alphabet);
      // Compare States mode against independently materialized Fitch sequence oracle.
      let oracle_states = count_states(&alphabet, &observed_seq, normalized_ranges, listed);
      assert_eq!(
        index.count_ranges(key, CompositionMode::States, raw_ranges, listed)?,
        oracle_states
      );
      // Compare all three modes against PathStates on both raw (possibly overlapping) and normalized ranges.
      for mode in [
        CompositionMode::States,
        CompositionMode::Reference,
        CompositionMode::Ancestral,
      ] {
        let expected = query_path_states(&states, &alphabet, key, mode, normalized_ranges, listed);
        assert_eq!(index.count_ranges(key, mode, raw_ranges, listed)?, expected);
        assert_eq!(index.count_ranges(key, mode, normalized_ranges, listed)?, expected);
      }
    }
    Ok(())
  }

  #[test]
  fn test_randomized_multiblock_trees_match_path_states() -> Result<(), Report> {
    let mut rng = get_random_number_generator(99);
    let alphabet = Alphabet::default();
    let chars = [
      AsciiChar::try_new(b'A')?,
      AsciiChar::try_new(b'C')?,
      AsciiChar::try_new(b'G')?,
      AsciiChar::try_new(b'T')?,
      alphabet.unknown(),
      alphabet.gap(),
    ];
    let NwkParse { graph, names, .. } = nwk_read(&b"(((s0,s1)i1,(s2,s3)i2)i3,((s4,s5)i4,(s6,s7)i5)i6)root;"[..])?;
    let schedule = GraphSchedule::new(&graph)?;

    for case in 0..10 {
      let length = 260 + case * 13;
      let mut base: Vec<AsciiChar> = std::iter::repeat_with(|| chars[rng.random_range(0..4)])
        .take(length)
        .collect();
      // Give some cases a gapped root block to stress descendant sources.
      if case % 2 == 0 {
        base[60..140].fill(alphabet.gap());
      }
      let mut inputs = NodeMap::new();
      for leaf in graph.get_nodes().filter(|n| graph.is_leaf(n.key())) {
        let mut s = base.clone();
        for _ in 0..8 {
          let pos = rng.random_range(0..length);
          s[pos] = chars[rng.random_range(0..4)];
        }
        // Random short and long gaps/insertions/unknowns.
        let r1 = rng.random_range(0..length - 80);
        let fill_ch = chars[rng.random_range(4..6)];
        s[r1..r1 + rng.random_range(1..80)].fill(fill_ch);
        if case % 2 == 0 && rng.random_bool(0.5) {
          let start = rng.random_range(60..100);
          let end = rng.random_range(start + 1..140);
          for pos in start..end {
            s[pos] = chars[rng.random_range(0..4)];
          }
        }
        inputs.insert(
          leaf.key(),
          NodeSeqInput {
            name: names[leaf.key()].to_owned(),
            seq: Some(Seq::from_iter(s)),
          },
        );
      }
      let fitch = create_fitch_partition(&graph, alphabet.clone(), inputs, &NoopCancel)?;
      let (partition, _) = fitch.into_marginal_sparse(&graph)?;
      let ranges_list = vec![
        vec![(0, length)],
        vec![(0, 64)],
        vec![(63, 129)],
        vec![(5, 70), (120, 195), (210, length)],
        vec![(60, 140)],
      ];
      let listed_list = vec![vec![], vec![0, 63, 64, 65, 127, 128, 139, length - 1]];
      assert_all_modes_match(&partition, &schedule, &ranges_list, &listed_list)?;
    }
    Ok(())
  }

  #[test]
  fn test_snapshot_sharing_invalidation_and_move_batch_rebuild() -> Result<(), Report> {
    let NwkParse {
      graph,
      names,
      branch_lengths,
      ..
    } = nwk_read(&b"((a:0.1,b:0.1)ab:0.1,(c:0.1,d:0.1)cd:0.1)root;"[..])?;
    let alphabet = Alphabet::default();
    let mut inputs = NodeMap::new();
    for leaf in graph.get_nodes().filter(|n| graph.is_leaf(n.key())) {
      let s = match &names[leaf.key()] {
        "a" => "ACGTACGTACGT",
        "b" => "ACGGACGTACGT",
        "c" => "ACGT----ACGT",
        _ => "ACGT----ACGG",
      };
      inputs.insert(
        leaf.key(),
        NodeSeqInput {
          name: names[leaf.key()].to_owned(),
          seq: Some(Seq::try_from_str(s)?),
        },
      );
    }
    let fitch = create_fitch_partition(&graph, alphabet, inputs, &NoopCancel)?;
    let (partition, node_states) = fitch.into_marginal_sparse(&graph)?;
    let schedule = GraphSchedule::new(&graph)?;

    // Shared Arc reused across repeated calls and cloned snapshots without mutation.
    let idx1 = partition.composition_index(&schedule)?;
    let idx2 = partition.composition_index(&schedule)?;
    assert!(Arc::ptr_eq(&idx1, &idx2));

    let mut trial = partition.clone();
    let idx_clone = trial.composition_index(&schedule)?;
    assert!(Arc::ptr_eq(&idx1, &idx_clone));

    // Mutating the clone invalidates only the clone; original snapshot keeps its Arc and counts.
    trial.root_sequence_mut()[0] = AsciiChar::try_new(b'T')?;
    let idx_mut = trial.composition_index(&schedule)?;
    assert!(!Arc::ptr_eq(&idx1, &idx_mut));
    assert!(Arc::ptr_eq(&idx1, &partition.composition_index(&schedule)?));
    assert_ne!(
      idx1.count_interval(schedule.preorder()[0], CompositionMode::Ancestral, 0, 12)?,
      idx_mut.count_interval(schedule.preorder()[0], CompositionMode::Ancestral, 0, 12)?,
    );

    // MoveBatch invalidates on entry and rebuilds on finish, matching a fresh CompositionIndex and legacy reader.
    let lengths: EdgeMap<f64> = branch_lengths.iter().map(|(k, v)| (k, v.unwrap_or(0.1))).collect();
    let recon = SparseReconstruction::seeded(partition.clone(), jc69(JC69Params::default())?, node_states);
    let pruned = find_edge_key(&graph, &names, "ab", "a").unwrap();
    let target = find_edge_key(&graph, &names, "cd", "c").unwrap();
    let mut moved_graph = graph.clone();
    let mut moved_lengths = lengths;
    let mut batch = MoveBatch::new(vec![recon])?;
    batch.apply(
      &mut moved_graph,
      &mut moved_lengths,
      Move {
        pruned,
        target,
        lengths: Lengths {
          above: 0.05,
          below: 0.05,
          pendant: 0.05,
        },
      },
    )?;
    let finished = batch.finish(&mut moved_graph)?;
    let moved_schedule = GraphSchedule::new(&moved_graph)?;
    let moved_part = &finished[0].partition;
    // Original partition snapshot is still unchanged.
    assert!(Arc::ptr_eq(&idx1, &partition.composition_index(&schedule)?));
    // Rebuilt index after MoveBatch::finish matches fresh build and legacy PathStates oracle in all modes.
    assert_all_modes_match(
      moved_part,
      &moved_schedule,
      &[vec![(0, 12)], vec![(0, 4), (4, 8), (8, 12)]],
      &[vec![], vec![0, 3, 4, 7, 11]],
    )?;
    Ok(())
  }

  // -------------------------------------------------------------------------
  // Step 1 real-data trace capture, verification and replay benchmark
  // -------------------------------------------------------------------------

  fn load_dataset(dir: &str) -> Result<Refined, Report> {
    let newick = std::fs::read(format!("{dir}/opt_pars.nwk"))?;
    let mut records = nuc_records(&std::fs::read_to_string(format!("{dir}/aln.fa"))?)?;
    for record in &mut records {
      apply_gap_fill(
        &mut record.seq,
        GapFill::OnlyTerminal,
        AsciiChar::from_byte_unchecked(b'-'),
        AsciiChar::from_byte_unchecked(b'N'),
      );
    }
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_slice())?;
    let (_, partition) = run_sparse_marginal_with_total_length(
      &graph,
      &branch_lengths,
      &names,
      &records,
      jc69(JC69Params::default())?,
      FoldTolerance::default(),
      None,
    )?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    Refined::new(graph, lengths, vec![partition], &NoopCancel)
  }

  fn replay_stats(label: &str, queries: &[RecordedCountQuery], states: &PathStates<'_>, index: &CompositionIndex, alphabet: &Alphabet) -> Result<(), Report> {
    if queries.is_empty() {
      eprintln!("{label}: 0 queries");
      return Ok(());
    }
    let mut by_mode = [0_usize; 3];
    let mut total_intervals = 0_usize;
    let mut total_listed = 0_usize;
    let mut max_intervals = 0_usize;
    let mut max_listed = 0_usize;
    for q in queries {
      match q.mode {
        CompositionMode::States => by_mode[0] += 1,
        CompositionMode::Reference => by_mode[1] += 1,
        CompositionMode::Ancestral => by_mode[2] += 1,
      }
      total_intervals += q.ranges.len();
      total_listed += q.listed.len();
      max_intervals = max_intervals.max(q.ranges.len());
      max_listed = max_listed.max(q.listed.len());
    }

    // Independent per-query validation: compare full count vectors across legacy PathStates, recorded production
    // trace, and the fresh CompositionIndex outside the timed loop.
    for (i, q) in queries.iter().enumerate() {
      let legacy = query_path_states(states, alphabet, q.key, q.mode, &q.ranges, &q.listed);
      let indexed = index.count_ranges(q.key, q.mode, &q.ranges, &q.listed)?;
      assert_eq!(
        indexed, legacy,
        "{label}: query #{i} indexed vs legacy mismatch at node {}, mode {:?}, ranges={:?}, listed={:?} (recorded={:?})",
        q.key, q.mode, q.ranges, q.listed, q.counts
      );
      assert_eq!(
        q.counts, legacy,
        "{label}: query #{i} recorded vs legacy mismatch at node {}, mode {:?}, ranges={:?}, listed={:?} (indexed={:?})",
        q.key, q.mode, q.ranges, q.listed, indexed
      );
    }

    // Warmup + paired interleaved timing (3 reps).
    let run_path = || {
      let mut checksum = 0_usize;
      for q in queries {
        let c = query_path_states(states, alphabet, q.key, q.mode, &q.ranges, &q.listed);
        checksum = checksum.wrapping_add(c[0]);
      }
      black_box(checksum)
    };
    let run_index = || {
      let mut checksum = 0_usize;
      for q in queries {
        let c = index.count_ranges(q.key, q.mode, &q.ranges, &q.listed).unwrap();
        checksum = checksum.wrapping_add(c[0]);
      }
      black_box(checksum)
    };

    let c1 = run_path();
    let c2 = run_index();
    assert_eq!(c1, c2);

    let mut path_ms = Vec::new();
    let mut index_ms = Vec::new();
    for rep in 0..3 {
      if rep % 2 == 0 {
        let t0 = Instant::now();
        run_path();
        path_ms.push(t0.elapsed().as_secs_f64() * 1e3);
        let t1 = Instant::now();
        run_index();
        index_ms.push(t1.elapsed().as_secs_f64() * 1e3);
      } else {
        let t1 = Instant::now();
        run_index();
        index_ms.push(t1.elapsed().as_secs_f64() * 1e3);
        let t0 = Instant::now();
        run_path();
        path_ms.push(t0.elapsed().as_secs_f64() * 1e3);
      }
    }
    path_ms.sort_by(f64::total_cmp);
    index_ms.sort_by(f64::total_cmp);
    let path_med = path_ms[1];
    let index_med = index_ms[1];
    let n = queries.len().to_f64_exact();
    eprintln!(
      "{label}: {} queries (S={}, R={}, A={}), avg_ranges={:.2} (max {}), avg_listed={:.2} (max {})",
      queries.len(),
      by_mode[0],
      by_mode[1],
      by_mode[2],
      total_intervals.to_f64_exact() / n,
      max_intervals,
      total_listed.to_f64_exact() / n,
      max_listed,
    );
    eprintln!(
      "  PathStates:       {:8.2} ms median ({:6.1} ns/query) [runs: {:.2}, {:.2}, {:.2}]",
      path_med,
      path_med * 1e6 / n,
      path_ms[0],
      path_ms[1],
      path_ms[2],
    );
    eprintln!(
      "  CompositionIndex: {:8.2} ms median ({:6.1} ns/query) [runs: {:.2}, {:.2}, {:.2}]  speedup={:.2}x",
      index_med,
      index_med * 1e6 / n,
      index_ms[0],
      index_ms[1],
      index_ms[2],
      path_med / index_med,
    );
    Ok(())
  }

  /// Captures real count queries from a marginal pass and a first SPR search on `SPR_DIR`, verifies exact agreement
  /// on every query, and compares `CompositionIndex` build/memory/replay cost against `PathStates`.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_composition_index_on_data() -> Result<(), Report> {
    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let refined = load_dataset(&dir)?;
    let part = &refined.partitions[0].partition;
    let schedule = GraphSchedule::new(&refined.graph)?;

    // Measure build time (3 reps): ancestral-only (production default) vs full 3-mode.
    let mut anc_build_ms = Vec::new();
    let mut full_build_ms = Vec::new();
    for _ in 0..3 {
      let t0 = Instant::now();
      let idx_anc = black_box(CompositionIndex::new_ancestral(part, &schedule)?);
      anc_build_ms.push(t0.elapsed().as_secs_f64() * 1e3);
      drop(idx_anc);
      let t1 = Instant::now();
      let idx_full = black_box(CompositionIndex::new(part, &schedule)?);
      full_build_ms.push(t1.elapsed().as_secs_f64() * 1e3);
      drop(idx_full);
    }
    anc_build_ms.sort_by(f64::total_cmp);
    full_build_ms.sort_by(f64::total_cmp);

    let states = PathStates::new(part, &schedule)?;
    let index = CompositionIndex::new_ancestral(part, &schedule)?;
    let full_index = CompositionIndex::new(part, &schedule)?;
    let anc_stats = index.stats();
    let stats = full_index.stats();
    eprintln!("=== {dir} ===");
    eprintln!(
      "Build median: AncestralOnly={:.2} ms (total {:.1} KB, branches={}, leaves={}, slices={}), Full3Mode={:.2} ms (total {:.1} KB, branches={}, leaves={}, slices={})",
      anc_build_ms[1],
      anc_stats.total_estimated_bytes.to_f64_exact() / 1024.0,
      anc_stats.unique_branches,
      anc_stats.unique_leaves,
      anc_stats.unique_literal_slices,
      full_build_ms[1],
      stats.total_estimated_bytes.to_f64_exact() / 1024.0,
      stats.unique_branches,
      stats.unique_leaves,
      stats.unique_literal_slices,
    );
    eprintln!(
      "Stats (full): nodes={}, len={}, blocks={}, height={}, distinct_roots={}/{}, literals={} ({:.1} KB)",
      stats.partition_nodes,
      stats.length,
      stats.n_blocks,
      stats.height,
      stats.distinct_root_handles,
      stats.partition_nodes * 3,
      stats.unique_literals,
      stats.literal_bytes.to_f64_exact() / 1024.0,
    );

    // Trace one fresh marginal pass.
    let (pass_res, pass_queries) = trace_count_queries(|| {
      refined.partitions[0]
        .clone()
        .marginal_update(&refined.graph, &refined.lengths, &NoopCancel)
    });
    drop(pass_res?);
    let pass_index = if pass_queries.iter().all(|q| index.supports(q.key, q.mode)) {
      &index
    } else {
      &full_index
    };
    replay_stats("marginal_pass", &pass_queries, &states, pass_index, &part.alphabet)?;

    // Trace one SPR search round.
    let settings = RoundSettings::search(10, 0, 0.001);
    let t_search = Instant::now();
    let (search_res, search_queries) = trace_count_queries(|| refined.search(&settings, &NoopCancel, &mut |_| {}));
    let candidates = search_res?;
    let search_ms = t_search.elapsed().as_secs_f64() * 1e3;
    eprintln!(
      "traced search: {} candidates in {:.1} ms ({} count queries)",
      candidates.len(),
      search_ms,
      search_queries.len()
    );
    let search_index = if search_queries.iter().all(|q| index.supports(q.key, q.mode)) {
      &index
    } else {
      &full_index
    };
    replay_stats("spr_search", &search_queries, &states, search_index, &part.alphabet)?;

    Ok(())
  }

  #[test]
  fn test_unavailable_mode_errors_rather_than_returning_zeros() -> Result<(), Report> {
    let NwkParse { graph, names, .. } = nwk_read(b"((A:0.1,B:0.1)X:0.1,C:0.1)R;".as_slice())?;
    let alphabet = Alphabet::default();
    let root_seq = Seq::try_from_str("ACGTACGT")?;
    let schedule = GraphSchedule::new(&graph)?;

    let mut obs_nodes = NodeMap::new();
    for node in graph.get_nodes() {
      obs_nodes.insert(node.key(), SparseNodeObs::new(&root_seq, &alphabet));
    }
    let mut obs_edges = EdgeMap::new();
    for edge in graph.get_edges() {
      obs_edges.insert(edge.key(), SparseEdgeObs::default());
    }
    let partition = PartitionMarginalSparse::new(
      alphabet.clone(),
      root_seq.len(),
      root_seq.clone(),
      obs_nodes,
      obs_edges,
      Inheritance::ALL,
    );
    let anc_only = CompositionIndex::new_ancestral(&partition, &schedule)?;

    let a_key = graph
      .get_nodes()
      .find(|n| &names[n.key()] == "A")
      .unwrap()
      .key();
    // Nonroot States and Reference are not built in new_ancestral and must error, never silently return zeros.
    drop(
      anc_only
        .count_ranges_clamped(a_key, CompositionMode::States, &[(0, 4)], &[])
        .unwrap_err(),
    );
    drop(
      anc_only
        .count_ranges_clamped(a_key, CompositionMode::Reference, &[(0, 4)], &[])
        .unwrap_err(),
    );
    drop(
      anc_only
        .state_at(&alphabet, a_key, CompositionMode::States, 0)
        .unwrap_err(),
    );
    // An available mode with an empty interval legitimately returns Ok(zeros).
    assert_eq!(
      anc_only
        .count_ranges_clamped(a_key, CompositionMode::Ancestral, &[(3, 3)], &[])?
        .as_slice(),
      &[0, 0, 0, 0]
    );
    assert_eq!(
      anc_only.state_at(&alphabet, a_key, CompositionMode::Ancestral, 0)?,
      Some(AsciiChar::from_byte_unchecked(b'A'))
    );

    // Out-of-partition node (absent from obs_nodes under restricted Inheritance) returns Ok(zeros) and Ok(None).
    let x_key = graph
      .get_nodes()
      .find(|n| &names[n.key()] == "X")
      .unwrap()
      .key();
    let b_key = graph
      .get_nodes()
      .find(|n| &names[n.key()] == "B")
      .unwrap()
      .key();
    let c_key = graph
      .get_nodes()
      .find(|n| &names[n.key()] == "C")
      .unwrap()
      .key();
    let mut sub_nodes = NodeMap::new();
    for k in [x_key, a_key, b_key] {
      sub_nodes.insert(k, SparseNodeObs::new(&root_seq, &alphabet));
    }
    let mut sub_edges = EdgeMap::new();
    let mut scopes = EdgeScopes::new(1);
    for edge in graph.get_edges() {
      if edge.source() == x_key {
        scopes.set(edge.key(), 0, SiteScope::Full)?;
        sub_edges.insert(edge.key(), SparseEdgeObs::default());
      }
    }
    let restricted_inh = Inheritance::segment(Arc::new(scopes), 0)?;
    let restricted_part = PartitionMarginalSparse::new(
      alphabet.clone(),
      root_seq.len(),
      root_seq,
      sub_nodes,
      sub_edges,
      restricted_inh,
    );
    let restricted_idx = CompositionIndex::new_ancestral(&restricted_part, &schedule)?;
    assert_eq!(
      restricted_idx
        .count_ranges_clamped(c_key, CompositionMode::Ancestral, &[(0, 8)], &[])?
        .as_slice(),
      &[0, 0, 0, 0]
    );
    assert_eq!(
      restricted_idx.state_at(&alphabet, c_key, CompositionMode::Ancestral, 0)?,
      None
    );
    Ok(())
  }

  #[test]
  fn test_non_canonical_ranges_and_state_traversals_match_oracle_across_alphabets() -> Result<(), Report> {
    let alphabets = [AlphabetName::Nuc, AlphabetName::Aa, AlphabetName::AaNoStop];
    for (idx, name) in alphabets.into_iter().enumerate() {
      let alphabet = Alphabet::new(name)?;
      let canonical: Vec<AsciiChar> = alphabet.canonical().collect();
      let gap = alphabet.gap();
      let unk = alphabet.unknown();
      let mut rng = get_random_number_generator(42 + u64::try_from(idx).unwrap_or(0));
      let len = 300;
      let mut s = Vec::with_capacity(len);
      for i in 0..len {
        if (30..55).contains(&i) {
          s.push(gap);
        } else if (120..135).contains(&i) {
          s.push(unk);
        } else {
          s.push(canonical[rng.random_range(0..canonical.len())]);
        }
      }
      let root_seq = Seq::from_iter(s);
      let NwkParse { graph, names, .. } = nwk_read(&b"((A:0.1,B:0.1)X:0.1,(C:0.1,D:0.1)Y:0.1)R;"[..])?;
      let schedule = GraphSchedule::new(&graph)?;
      let mut obs_nodes = NodeMap::new();
      let mut obs_edges = EdgeMap::new();
      for node in graph.get_nodes() {
        let mut seq = root_seq.clone();
        if &names[node.key()] == "B" {
          for ch in &mut seq.as_mut_slice()[70..95] {
            *ch = unk;
          }
        }
        obs_nodes.insert(node.key(), SparseNodeObs::new(&seq, &alphabet));
      }
      for edge in graph.get_edges() {
        let mut indels = Vec::new();
        let mut subs = Vec::new();
        if &names[edge.target()] == "A" {
          // Insert canonical sequence across a root gap.
          let ins_seq: Seq = (0..25).map(|i| canonical[i % canonical.len()]).collect();
          indels.push(InDel {
            kind: InDelKind::Insertion,
            range: (30, 55),
            seq: ins_seq,
            split_from: None,
          });
          subs.push(Sub::new(root_seq[10], 10_usize, canonical[0])?);
        } else if &names[edge.target()] == "C" {
          // Delete a canonical range.
          let del_seq: Seq = root_seq.as_slice()[150..230].iter().copied().collect();
          indels.push(InDel {
            kind: InDelKind::Deletion,
            range: (150, 230),
            seq: del_seq,
            split_from: None,
          });
        }
        obs_edges.insert(edge.key(), SparseEdgeObs::new(subs, indels));
      }
      let partition = PartitionMarginalSparse::new(
        alphabet.clone(),
        len,
        root_seq,
        obs_nodes,
        obs_edges,
        Inheritance::ALL,
      );
      let index = CompositionIndex::new(&partition, &schedule)?;
      let query_ranges = [(0, 60), (65, 140), (145, 250), (260, len)];
      let query_points: Vec<usize> = (0..len).step_by(3).collect();

      for &key in schedule.preorder() {
        for mode in [
          CompositionMode::States,
          CompositionMode::Reference,
          CompositionMode::Ancestral,
        ] {
          let mut expected_all = Vec::with_capacity(len);
          for pos in 0..len {
            expected_all.push(index.state_at(&alphabet, key, mode, pos)?);
          }
          // Check for_each_point_state
          let mut got_points = Vec::new();
          index.for_each_point_state(&alphabet, key, mode, &query_points, &mut |pos, st| {
            got_points.push((pos, st));
          })?;
          let exp_points: Vec<(usize, Option<AsciiChar>)> =
            query_points.iter().map(|&p| (p, expected_all[p])).collect();
          assert_eq!(got_points, exp_points, "point mismatch for {name:?} node {key} mode {mode:?}");

          // Check for_each_range_state
          let mut got_ranges = Vec::new();
          index.for_each_range_state(&alphabet, key, mode, &query_ranges, &mut |pos, st| {
            got_ranges.push((pos, st));
          })?;
          let exp_ranges: Vec<(usize, Option<AsciiChar>)> = query_ranges
            .iter()
            .flat_map(|&(s, e)| (s..e).map(|p| (p, expected_all[p])))
            .collect();
          assert_eq!(got_ranges, exp_ranges, "range mismatch for {name:?} node {key} mode {mode:?}");

          // Check non_canonical_ranges
          let got_non_canon = index.non_canonical_ranges(key, mode, &query_ranges)?;
          let mut exp_non_canon: Vec<(usize, usize)> = Vec::new();
          for &(s, e) in &query_ranges {
            for pos in s..e {
              if expected_all[pos].is_none() {
                match exp_non_canon.last_mut() {
                  Some(last) if last.1 == pos => last.1 = pos + 1,
                  _ => exp_non_canon.push((pos, pos + 1)),
                }
              }
            }
          }
          assert_eq!(
            got_non_canon, exp_non_canon,
            "non_canonical_ranges mismatch for {name:?} node {key} mode {mode:?}"
          );
        }
      }
    }
    Ok(())
  }

  #[test]
  fn test_non_canonical_ranges_fast_on_million_bp_indel() -> Result<(), Report> {
    let alphabet = Alphabet::default();
    let width = 1_000_000;
    let total_len = width + 16;
    let mut root_bytes = vec![b'-'; total_len];
    root_bytes[..8].fill(b'A');
    root_bytes[total_len - 8..].fill(b'C');
    let root_seq: Seq = root_bytes.into_iter().map(AsciiChar::from_byte_unchecked).collect();

    let NwkParse { graph, names, .. } = nwk_read(&b"(A:0.1,B:0.1)R;"[..])?;
    let schedule = GraphSchedule::new(&graph)?;
    let mut obs_nodes = NodeMap::new();
    let mut obs_edges = EdgeMap::new();
    for node in graph.get_nodes() {
      obs_nodes.insert(node.key(), SparseNodeObs::new(&root_seq, &alphabet));
    }
    let ins_seq: Seq = (0..width)
      .map(|i| AsciiChar::from_byte_unchecked(b"ACGT"[i % 4]))
      .collect();
    for edge in graph.get_edges() {
      let indels = if &names[edge.target()] == "A" {
        vec![InDel {
          kind: InDelKind::Insertion,
          range: (8, 8 + width),
          seq: ins_seq.clone(),
          split_from: None,
        }]
      } else {
        vec![]
      };
      obs_edges.insert(edge.key(), SparseEdgeObs::new(vec![], indels));
    }
    let partition = PartitionMarginalSparse::new(
      alphabet,
      total_len,
      root_seq,
      obs_nodes,
      obs_edges,
      Inheritance::ALL,
    );
    let states = PathStates::new(&partition, &schedule)?;
    let root_key = graph.get_nodes().find(|n| &names[n.key()] == "R").unwrap().key();
    let b_key = graph.get_nodes().find(|n| &names[n.key()] == "B").unwrap().key();

    // Root inherits the 1M-bp insertion source in Ancestral mode -> zero gaps across the entire 1M-bp range!
    let t0 = Instant::now();
    for _ in 0..100 {
      assert!(states.node(root_key).ancestral_gaps(&[(8, 8 + width)]).is_empty());
      assert!(states.node(b_key).ancestral_gaps(&[(8, 8 + width)]).is_empty());
    }
    assert!(
      t0.elapsed().as_millis() < 200,
      "200 ancestral_gaps queries over a 1M-bp indel took {:?} (expected O(1) prefix-sum skip)",
      t0.elapsed()
    );
    Ok(())
  }

  #[test]
  fn test_widening_homogeneous_interval_keeps_work_sublinear_for_dna_and_aa() -> Result<(), Report> {
    use crate::alphabet::alphabet::AlphabetName;
    use crate::partition::storage::composition_index::with_query_work_counters;

    for name in [AlphabetName::Nuc, AlphabetName::Aa] {
      let alphabet = Alphabet::new(name)?;
      let canonical: Vec<AsciiChar> = alphabet.canonical().collect();
      let len = 32_019; // includes a partial final block
      let root_seq: Seq = (0..len).map(|i| canonical[i % canonical.len()]).collect();
      let NwkParse { graph, names, .. } = nwk_read(&b"(A:0.1,B:0.1)R;"[..])?;
      let schedule = GraphSchedule::new(&graph)?;
      let mut obs_nodes = NodeMap::new();
      let mut obs_edges = EdgeMap::new();
      for node in graph.get_nodes() {
        obs_nodes.insert(node.key(), SparseNodeObs::new(&root_seq, &alphabet));
      }
      for edge in graph.get_edges() {
        obs_edges.insert(edge.key(), SparseEdgeObs::new(vec![], vec![]));
      }
      let partition = PartitionMarginalSparse::new(
        alphabet.clone(),
        len,
        root_seq,
        obs_nodes,
        obs_edges,
        Inheritance::ALL,
      );
      let index = CompositionIndex::new(&partition, &schedule)?;
      let a_key = graph.get_nodes().find(|n| &names[n.key()] == "A").unwrap().key();

      let (narrow_counts, narrow_work) =
        with_query_work_counters(|| index.count_ranges(a_key, CompositionMode::Ancestral, &[(128, 256)], &[]));
      let (wide_counts, wide_work) =
        with_query_work_counters(|| index.count_ranges(a_key, CompositionMode::Ancestral, &[(128, 32_000)], &[]));
      assert_eq!(narrow_counts?.iter().sum::<usize>(), 128);
      assert_eq!(wide_counts?.iter().sum::<usize>(), 32_000 - 128);
      // Widening 250x must not cause per-site or per-block visits: O(log L) branches only.
      assert!(
        wide_work.branches_visited <= 40 && wide_work.leaves_visited <= 4,
        "{name:?}: wide count visited too many nodes: {wide_work:?} (narrow: {narrow_work:?})"
      );

      let (wide_gaps, gap_work) =
        with_query_work_counters(|| index.non_canonical_ranges(a_key, CompositionMode::Ancestral, &[(128, 32_000)]));
      assert!(wide_gaps?.is_empty());
      assert_eq!(
        gap_work.branches_visited, 0,
        "{name:?}: fully canonical root branch should short-circuit non_canonical_ranges immediately: {gap_work:?}"
      );
      assert_eq!(gap_work.leaves_visited, 0);
    }
    Ok(())
  }
}
