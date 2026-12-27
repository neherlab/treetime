use super::super::counts::{Counts, FitchCounts};
use super::super::path_states::PathStates;
use crate::cancel::NoopCancel;
use crate::partition::history::EdgeEdits;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::reconstruct::mark_unknown;
use crate::seq::composition::Composition;
use crate::seq::find_char_ranges::find_letter_ranges;
use eyre::Report;
use itertools::Itertools;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::Seq;
use treetime_utils::interval::range::range_contains;

impl SparseReconstruction {
  /// Exhaustive oracle for small fixtures. Replay edits independently of the path reader
  /// and enumerate residues instead of using the persistent interval tree.
  pub(crate) fn check_fitch_counts(&self, graph: &Graph) -> Result<NodeMap<Composition>, Report> {
    let p = &self.partition;
    let schedule = GraphSchedule::new(graph)?;
    let states = PathStates::new(p, &schedule)?;
    let index = FitchCounts::prepare(p, &schedule, &states, self.counts.clone(), &NoopCancel)?;
    let mut sequences = NodeMap::<Seq>::new();
    let mut compositions = NodeMap::new();
    let cuts = p
      .obs_nodes
      .values()
      .flat_map(|obs| obs.ranges.non_char.iter().copied().flat_map(<[usize; 2]>::from))
      .chain([0, p.length])
      .sorted_unstable()
      .dedup()
      .collect_vec();
    for &key in schedule.preorder() {
      let Some(obs) = p.obs_nodes.get(key) else { continue };
      let seq = if let Some((_, parent, edge)) = p.inheritance.parent(&schedule, key) {
        let mut seq = sequences[&parent].clone();
        let edits = &p.obs_edges[&edge];
        for indel in &edits.indels {
          let (start, end) = indel.range;
          if indel.is_deletion() {
            assert_eq!(&seq[start..end], indel.seq.as_slice(), "deletion on edge {edge}");
          } else {
            assert!(
              seq[start..end].iter().all(|&c| c == p.alphabet.gap()),
              "insertion on edge {edge}"
            );
          }
        }
        EdgeEdits::fitch(edits, &p.alphabet).apply(&mut seq);
        seq
      } else {
        p.root_sequence.clone()
      };
      assert_eq!(
        find_letter_ranges(&seq, p.alphabet.gap()),
        obs.ranges.gaps,
        "gaps at {key}"
      );
      let marked = mark_unknown(seq.clone(), obs, &p.alphabet);
      let composition = Composition::with_seq(&marked, &p.alphabet);
      for (c, &n) in p.alphabet.canonical().zip(index.observed(key)) {
        assert_eq!(composition.get(c), Some(n), "covered {c} at {key}");
      }
      for (i, &start) in cuts.iter().enumerate() {
        for &end in &cuts[i + 1..] {
          let mut actual = Counts::from_elem(0, p.alphabet.n_canonical());
          index.add_unlisted(key, start, end, std::iter::empty(), &mut actual)?;
          for (c, n) in p.alphabet.canonical().zip(actual) {
            assert_eq!(
              seq[start..end].iter().filter(|&&s| s == c).count(),
              n,
              "{c} at {key} in {start}..{end}"
            );
          }
        }
      }
      sequences.insert(key, seq);
      compositions.insert(key, composition);
    }
    let mut absent = NodeMap::<Vec<bool>>::new();
    for &key in schedule.postorder() {
      let Some(obs) = p.obs_nodes.get(key) else { continue };
      let children = p
        .inheritance
        .children(&schedule, key)
        .map(|(_, child, _)| child)
        .collect_vec();
      let missing = (0..p.length)
        .map(|pos| {
          let gap = sequences[&key][pos] == p.alphabet.gap();
          let unknown = range_contains(&obs.ranges.unknown, pos);
          assert_eq!(
            gap || unknown,
            range_contains(&obs.ranges.non_char, pos),
            "mask at {key}:{pos}"
          );
          if children.is_empty() {
            return gap || unknown;
          }
          let no_data = children.iter().all(|child| absent[child][pos]);
          // A node without data can also inherit a gap. Fitch construction then records both.
          assert_eq!(no_data && !gap, unknown && !gap, "unknown at {key}:{pos}");
          assert!(no_data || !unknown, "masked data at {key}:{pos}");
          // Data below an independent insertion say nothing about the states above the gap.
          no_data || gap
        })
        .collect();
      absent.insert(key, missing);
    }
    Ok(compositions)
  }
}

#[test]
fn equal_edge_histories_still_require_the_same_parents_and_alphabet() -> Result<(), Report> {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::test_utils::{find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use std::sync::Arc;
  use treetime_graph::reroot::apply_reroot_topology;
  use treetime_io::nwk::nwk_read;

  // All nodes have the same sequence. Inverting one edge changes only parent links.
  let tree = "((A:0.1,B:0.2)X:0.1,C:0.3)R;";
  let mut parsed = nwk_read(tree.as_bytes())?;
  let (_, sparse) = run_sparse_marginal_with_newick(tree, ">A\nAC\n>B\nAC\n>C\nAC\n", &make_nonuniform_gtr()?)?;
  let cached = sparse.counts.unwrap();
  let mut partition = sparse.partition;
  let graph = &mut parsed.graph;
  let root = graph.get_exactly_one_root()?.key();
  let target = find_node_key_by_name(graph, &parsed.names, "X").unwrap();
  apply_reroot_topology(graph, root, target)?;
  let schedule = GraphSchedule::new(graph)?;
  let prepare = |p: &super::super::partition::PartitionMarginalSparse, old| {
    let states = PathStates::new(p, &schedule)?;
    FitchCounts::prepare(p, &schedule, &states, Some(old), &NoopCancel)
  };
  let moved = prepare(&partition, Arc::clone(&cached))?;
  assert!(!Arc::ptr_eq(&cached, &moved));
  partition.alphabet = Alphabet::new(AlphabetName::Aa)?;
  let changed = prepare(&partition, Arc::clone(&moved))?;
  assert!(!Arc::ptr_eq(&moved, &changed));
  assert_eq!(partition.alphabet.n_canonical(), changed.observed(root).len());
  Ok(())
}

#[test]
fn coverage_propagates_until_a_sibling_already_has_data() -> Result<(), Report> {
  use crate::test_utils::{find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use treetime_io::nwk::nwk_read;

  let tree = "((((A:0.1,B:0.1)X:0.1,C:0.1)Y:0.1,D:0.1)Z:0.1,E:0.1)R;";
  let parsed = nwk_read(tree.as_bytes())?;
  let graph = &parsed.graph;
  let key = |name| find_node_key_by_name(graph, &parsed.names, name).unwrap();
  let (_, mut sparse) = run_sparse_marginal_with_newick(
    tree,
    ">A\nAA\n>B\nNA\n>C\nNA\n>D\nAA\n>E\nAA\n",
    &make_nonuniform_gtr()?,
  )?;
  let p = &mut sparse.partition;
  // Simulate stale masks after A becomes informative. D already covers Z.
  for name in ["X", "Y"] {
    p.obs_nodes.get_mut(key(name)).unwrap().ranges.set_unknown(vec![(0, 1)]);
  }
  // A missing root observation makes a walk beyond Z detectable.
  let root = p.obs_nodes.remove(key("R")).unwrap();
  p.refresh_unknown_upwards(graph, key("X"))?;
  let error = p.refresh_unknown(graph, key("R")).unwrap_err();
  assert!(error.to_string().contains("has no sequence observation"));
  p.obs_nodes.insert(key("R"), root);
  sparse.check_fitch_counts(graph)?;
  Ok(())
}
