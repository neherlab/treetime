use super::super::super::alignment_indels::sparse_alignment_groups;
use super::*;
use crate::alphabet::alphabet::Alphabet;
use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::NoopCancel;
use crate::gtr::get_gtr::{GtrModel, JC69Params};
use crate::partition::create::Representation;
use crate::test_utils::{
  codon_partition_set, find_node_key_by_name, leaf_seq_inputs, nuc_records, sequence_source, whole_alignment_set,
};
use ndarray::Array1;
use treetime_graph::schedule::GraphSchedule;
use treetime_io::nwk::nwk_read;
use treetime_primitives::AsciiChar;

// Independent pruning oracle. Keep every surviving gap fixed: a new
// Fitch resolution after moving S can change more than the junction.
fn explicit(
  tree: &str,
  fit: &SparseReconstruction,
  keys: &BTreeMap<String, GraphNodeKey>,
  leaves: &BTreeMap<String, treetime_primitives::Seq>,
  junction: &[(usize, usize)],
) -> Result<f64, Report> {
  let parsed = nwk_read(tree.as_bytes())?;
  let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
  let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
  let model = &fit.gtr;
  let mut score = 0.;
  for pos in 0..fit.partition.length {
    let gap = |key: GraphNodeKey| {
      let name = parsed.names[key].to_string();
      let ranges = if name == "J" {
        junction
      } else {
        &fit.partition.obs_nodes[&keys[&name]].ranges.gaps
      };
      range_contains(ranges, pos)
    };
    let mut rows = BTreeMap::<GraphNodeKey, Array1<f64>>::new();
    for &key in schedule.schedule().postorder() {
      if gap(key) {
        continue;
      }
      let name = parsed.names[key].to_string();
      let mut row = Array1::ones(model.pi().len());
      if let Some(seq) = leaves.get(&name) {
        if seq[pos] != AsciiChar::from_byte_unchecked(b'N') {
          let state = seq[pos];
          row.assign(fit.partition.alphabet.get_profile(state)?);
        }
      }
      for &(child, edge) in schedule.children(key) {
        if let Some(below) = rows.get(&child) {
          let matrix = model.expQt(fix_branch_length(fit.partition.total_length, lengths[&edge]));
          row *= &matrix.t().dot(below);
        }
      }
      if schedule.parent(key).is_none_or(|(parent, _)| gap(parent)) {
        score += model.pi().dot(&row).ln();
      }
      rows.insert(key, row);
    }
  }
  Ok(score)
}

#[rstest::rstest]
#[case::overlap(
  "AC----GTACGT",
  "AC----GTACGT",
  "ACGTA----CGT",
  "TCGTA----CGT",
  "ACGTACGTACGT",
  false
)]
#[case::upward(
  "AC----GTACGT",
  "AC----GTACGT",
  "ACGTACGTACGT",
  "TCGTACGTACGT",
  "AC----GTACGT",
  false
)]
#[case::sibling(
  "AC----GTACGT",
  "AC----GTACGT",
  "ACGTACGTACGT",
  "TCGTACGTACGT",
  "ACGTACGTACGT",
  false
)]
#[case::detached(
  "ACGTACGTACGT",
  "ACGTACGTACGT",
  "TC----GTACGT",
  "GC----GTACGT",
  "ACGTACGTACGT",
  false
)]
#[case::missing(
  "ACNNNNGTACGT",
  "ACNNNNGTACGT",
  "ACGTACGTACGT",
  "TCGTACGTACGT",
  "AC----GTACGT",
  false
)]
#[case::reconnect("ACGCATTGACGT", "ACGCATTGACGA", "TCGTACGTACGT", "TCGTGCGTACGT", "ACGTACGTACGT", true)]
#[case::regain("ACGCATTGACGT", "ACGCATTGACGA", "TCGTACGTACGT", "TCGTGCGTACGT", "ACGNNNNNNCGT", true)]
fn deleted_ranges_match_fixed_histories(
  #[case] a: &str,
  #[case] b: &str,
  #[case] g: &str,
  #[case] h: &str,
  #[case] w: &str,
  #[case] reconnect: bool,
) -> Result<(), Report> {
  let s = "(G:0.08,H:0.12)S";
  let v = "(A:0.1,B:0.1)V";
  let u = format!("({v}:0.1,W:0.1)U");
  let remaining = format!("({u}:0.1,D:0.1,E:0.1)R;");
  let original = remaining.replace(&format!("{v}:0.1"), &format!("({v}:0.06,{s}:0.2)X:0.04"));
  let data = format!(">A\n{a}\n>B\n{b}\n>G\n{g}\n>H\n{h}\n>W\n{w}\n>D\nGCGTTCGTACGT\n>E\nACGTACGTAGGT\n");
  let leaves = nuc_records(&data)?
    .into_iter()
    .map(|record| (record.name, record.seq))
    .collect();
  let parsed = nwk_read(original.as_bytes())?;
  let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
  let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
  let keys = schedule
    .schedule()
    .preorder()
    .iter()
    .map(|&key| (parsed.names[key].to_string(), key))
    .collect::<BTreeMap<_, _>>();
  let key = |name| find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
  let build = |split: bool| -> Result<_, Report> {
    let source = sequence_source(
      Alphabet::default(),
      leaf_seq_inputs(&parsed.graph, &parsed.names, nuc_records(&data)?),
    )?;
    let make = if split {
      codon_partition_set
    } else {
      whole_alignment_set
    };
    let mut set = make(
      Representation::Sparse,
      &GtrModel::JC69(JC69Params::default()),
      &parsed.graph,
      vec![source],
      &lengths,
    )?;
    if reconnect {
      // A previous edit can leave a deleted interval above X followed by
      // independent insertions on both children. Fresh Fitch would erase
      // that history, so install it explicitly before fitting messages.
      use super::super::super::sequences::fitch_sequence;
      use crate::seq::indel::indels_between;
      let [group] = sparse_alignment_groups(set.sparse_mut())?.try_into().unwrap();
      for (slot, fit) in set.sparse_mut().iter_mut().enumerate() {
        let part = &mut fit.partition;
        let mut ranges = vec![];
        for i in 0..part.length {
          if (3..9).contains(&group.layout.column(slot, i)?) {
            ranges.push((i, i + 1));
          }
        }
        let ranges = range_union(&[ranges]);
        let old = |name| fitch_sequence(part, schedule.schedule(), key(name));
        let above = old("U")?;
        let below = old("V")?;
        let subtree = old("S")?;
        let fork = old("X")?;
        part
          .obs_nodes
          .get_mut(key("X"))
          .unwrap()
          .ranges
          .set_gaps(ranges.clone());
        for (name, events) in [
          ("X", indels_between(&[], &ranges, &above, &fork)),
          ("V", indels_between(&ranges, &[], &fork, &below)),
          ("S", indels_between(&ranges, &[], &fork, &subtree)),
        ] {
          let id = schedule.parent(key(name)).unwrap().1;
          let edge = part.obs_edges.get_mut(id).unwrap();
          edge.set_fitch_subs(
            edge
              .fitch_subs()
              .iter()
              .filter(|s| !range_contains(&ranges, s.pos()))
              .cloned()
              .collect(),
          );
          edge.indels = events;
        }
        part.refresh_unknown_upwards(&parsed.graph, key("U"))?;
      }
    }
    let (mut set, _) = set.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    Ok(set.sparse_mut().to_vec())
  };
  let whole = build(false)?;
  let split = build(true)?;
  let fit = &whole[0];
  let lh = |tree: &str, gaps: &[(usize, usize)]| explicit(tree, fit, &keys, &leaves, gaps);
  let forest = lh(&remaining, &[])? + lh(&format!("{s};"), &[])?;
  let gaps = |name: &str| fit.partition.obs_nodes[&keys[name]].ranges.gaps.clone();
  let mut expected = BTreeMap::new();
  for (name, parent, target) in [
    ("V", "U", v),
    ("A", "V", "A"),
    ("B", "V", "B"),
    ("W", "U", "W"),
    ("U", "R", u.as_str()),
    ("D", "R", "D"),
    ("E", "R", "E"),
  ] {
    let rebuild = |upper: f64, lower: f64, mask: &[(usize, usize)]| {
      let tree = remaining.replace(
        &format!("{target}:0.1"),
        &format!("({target}:{lower},{s}:0.2)J:{upper}"),
      );
      Ok::<_, Report>(lh(&tree, mask)? - forest)
    };
    let mut mask = vec![];
    for pos in 0..12 {
      if [parent, name, "S"]
        .iter()
        .filter(|n| range_contains(&gaps(n), pos))
        .count()
        >= 2
      {
        mask.push((pos, pos + 1));
      }
    }
    expected.insert(
      key(name),
      Budgets {
        split: if name == "V" {
          lh(&original, &[])? - forest
        } else {
          rebuild(0.05, 0.05, &mask)?
        },
        at_parent: matches!(name, "V" | "U")
          .then(|| rebuild(0., 0.1, &gaps(parent)))
          .transpose()?,
        at_child: (name == "V").then(|| rebuild(0.1, 0., &gaps(name))).transpose()?,
      },
    );
  }
  let mut calibrated = Vec::new();
  for fits in [&whole, &split] {
    let walk = history::PartitionWalk::new(fits, &schedule, &lengths, &NoopCancel)?;
    calibrated.push(search::calibrate(
      &walk,
      key("S"),
      2,
      fit.partition.total_length,
      &NoopCancel,
    )?);
    for method in [Method::Fresh, Method::Replace] {
      let scores = walk.score(key("S"), 2, &NoopCancel, true, method, false)?;
      if reconnect {
        for work in &scores.work {
          assert_eq!(work.deletion_seeds, 0);
          assert_eq!(work.ancestor_edges, 0);
          if method == Method::Replace && w.contains('N') && fits.len() == 1 {
            assert!(work.frames.contains_key(&TrialKind::Masked));
            assert!(work.frames.contains_key(&TrialKind::Replaced));
            assert!(!work.frames.contains_key(&TrialKind::Fallback));
          }
        }
      }
      let mut pending = expected.clone();
      for (child, _, actual) in scores.trials {
        let want = pending.remove(&child).unwrap();
        for (label, a, b) in [
          ("split", Some(actual.split), Some(want.split)),
          ("parent", actual.at_parent, want.at_parent),
          ("child", actual.at_child, want.at_child),
        ] {
          assert_eq!(a.is_some(), b.is_some());
          if let (Some(a), Some(b)) = (a, b) {
            assert!(
              (a - b).abs() < 1e-9,
              "{} {label} in {} partitions got {a}, expected {b}",
              &parsed.names[child],
              fits.len()
            );
          }
        }
      }
      assert!(pending.is_empty());
    }
  }
  assert_eq!(calibrated[0].len(), calibrated[1].len());
  for ((a, x), (b, y)) in calibrated[0].iter().zip(&calibrated[1]) {
    assert!((x - y).abs() < 1e-9, "whole {x} split {y}");
    for (u, v) in [(a.upper, b.upper), (a.lower, b.lower), (a.pendant, b.pendant)] {
      assert!((u - v).abs() < 1e-9, "whole length {u} split length {v}");
    }
  }
  let prune = Prune::new(&schedule, key("S"))?;
  let suppression = prune.suppressed.unwrap();
  let merged = suppression.histories(&split, &sparse_alignment_groups(&split)?)?;
  let [group] = sparse_alignment_groups(&split)?.try_into().unwrap();
  let indels = group
    .layout
    .assemble_indels(&merged.iter().map(|edge| edge.indels.clone()).collect::<Vec<_>>())?;
  let subs = group
    .layout
    .assemble_substitutions(&merged.iter().map(|edge| edge.fitch_subs().to_vec()).collect::<Vec<_>>())?;
  let reference = suppression.histories(&whole, &sparse_alignment_groups(&whole)?)?;
  assert_eq!(reference[0].indels, indels);
  assert_eq!(reference[0].fitch_subs(), subs);
  Ok(())
}

// W shares only part of S's insertion, but some codon positions see
// identical local ranges. Crossing W and back must not split S's event
// before the exact match on T is considered.
#[rstest::rstest]
#[case::overlap(false)]
#[case::hidden_boundary(true)]
fn partial_overlap_does_not_change_the_next_sibling(#[case] hidden: bool) -> Result<(), Report> {
  let tree = "((W:0.1,T:0.1,C:0.1,S:0.2)P:0.1,D:0.1,E:0.1)R;";
  let data = if hidden {
    ">W\nAACG-AC--TTT\n>T\nAACG-GCGTTTT\n>C\nA--------TTT\n>S\nAACG-ACGTTTT\n>D\nA--------TTT\n>E\nA--------TTT\n"
  } else {
    ">W\nAACGTAC--TTT\n>T\nAACGTGCGTTTT\n>C\nA--------TTT\n>S\nAACGTACGTTTT\n>D\nA--------TTT\n>E\nA--------TTT\n"
  };
  let parsed = nwk_read(tree.as_bytes())?;
  let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
  let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
  let keys = schedule
    .schedule()
    .preorder()
    .iter()
    .map(|&key| (parsed.names[key].to_string(), key))
    .collect::<BTreeMap<_, _>>();
  let leaves = nuc_records(data)?.into_iter().map(|r| (r.name, r.seq)).collect();
  let mut reference = BTreeMap::new();
  for split in [false, true] {
    let source = sequence_source(
      Alphabet::default(),
      leaf_seq_inputs(&parsed.graph, &parsed.names, nuc_records(data)?),
    )?;
    let make = if split {
      codon_partition_set
    } else {
      whole_alignment_set
    };
    let set = make(
      Representation::Sparse,
      &GtrModel::JC69(JC69Params::default()),
      &parsed.graph,
      vec![source],
      &lengths,
    )?;
    let (mut set, _) = set.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
    let fits = set.sparse_mut();
    let remaining = tree.replace(",S:0.2", "");
    if !split {
      let lh = |tree: &str, gaps: &[(usize, usize)]| explicit(tree, &fits[0], &keys, &leaves, gaps);
      let forest = lh(&remaining, &[])? + lh("S;", &[])?;
      let masks = if hidden {
        [("W", &[(4, 9)][..]), ("T", &[(4, 5)][..])]
      } else {
        [("W", &[(1, 9)][..]), ("T", &[][..])]
      };
      for (target, mask) in masks {
        let joined = remaining.replace(&format!("{target}:0.1"), &format!("({target}:0.05,S:0.2)J:0.05"));
        reference.insert(keys[target], lh(&joined, mask)? - forest);
      }
      assert!((reference[&keys["T"]] - reference[&keys["W"]]).abs() > 1e-3);
    }
    let walk = history::PartitionWalk::new(fits, &schedule, &lengths, &NoopCancel)?;
    for (radius, method) in [(1, Method::Fresh), (2, Method::Replace), (1, Method::Replace)] {
      let mut pending = reference.clone();
      for (child, _, budget) in walk.score(keys["S"], radius, &NoopCancel, true, method, false)?.trials {
        if let Some(expected) = pending.remove(&child) {
          assert!(
            (budget.split - expected).abs() < 1e-9,
            "split={split} {} got {} expected {expected}",
            &parsed.names[child],
            budget.split
          );
        }
      }
      assert!(pending.is_empty());
    }
  }
  Ok(())
}
