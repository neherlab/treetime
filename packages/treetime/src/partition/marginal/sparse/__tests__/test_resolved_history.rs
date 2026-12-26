use crate::ancestral::partition::AncestralPartition;
use crate::partition::alignment_sequences::{PartitionSequences, StreamOptions};
use crate::partition::create::Representation;
use crate::partition::history::{DESCENDANT_SEQUENCES, History};
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::reconstruction::{MarginalReconstruction, SparseReconstruction};
use crate::seq::sink::{SeqStream, SeqTrack};
use crate::test_utils::RecordingSeqSink;
use crate::test_utils::find_node_key_by_name;
use crate::test_utils::{make_nonuniform_gtr, run_dense_marginal_with_newick, run_sparse_marginal_with_newick};
use eyre::Report;
use treetime_graph::key_map::NodeMap;
use treetime_graph::keymap;
use treetime_graph::schedule::GraphSchedule;
use treetime_io::nwk::nwk_read;
use treetime_primitives::Seq;
use treetime_utils::interval::range::range_contains;
use treetime_utils::o;

const TREE: &str = "(((A:0.01,B:0.01)X:10,C:0.001)Y:0.001,D:0.001)R;";
const DATA: &str = ">A\nNNR-N\n>B\nNNGNN\n>C\nACGAN\n>D\nACGAN\n";

fn fitch_distance(sparse: &SparseReconstruction, schedule: &GraphSchedule<'_>) -> Result<(usize, usize), Report> {
  let alphabet = &sparse.partition.alphabet;
  let history = History::Marginal(sparse);
  let mut differences = 0;
  let mut compared = 0;
  for &key in schedule.preorder() {
    if !sparse.node_states.contains_key(key) {
      continue;
    }
    let missing = &sparse.partition.obs_nodes[&key].ranges.non_char;
    let reference = crate::partition::marginal::sparse::sequences::fitch_sequence(&sparse.partition, schedule, key)?;
    let resolved = history.sequence(schedule, key, true)?;
    for (pos, (&a, &b)) in reference.iter().zip(resolved.iter()).enumerate() {
      if alphabet.is_canonical(a) && alphabet.is_canonical(b) && !range_contains(missing, pos) {
        compared += 1;
        differences += usize::from(a != b);
      }
    }
  }
  Ok((differences, compared))
}

#[test]
fn test_resolved_history_inherits_across_long_unobserved_edges() -> Result<(), Report> {
  let parsed = nwk_read(TREE.as_bytes())?;
  let graph = &parsed.graph;
  let (_, sparse) = run_sparse_marginal_with_newick(TREE, DATA, &make_nonuniform_gtr()?)?;
  let reconstruction = MarginalReconstruction::Sparse(sparse);
  for node in graph.get_nodes() {
    let key = node.key();
    let name = &parsed.names[key];
    let calls = reconstruction.node_sequence(graph, true, key)?;
    let observed = reconstruction.node_sequence(graph, false, key)?;
    if let Some((parent, _)) = graph.node_parent(key)? {
      let from = reconstruction.node_sequence(graph, true, parent)?;
      for pos in [0, 1, 4] {
        assert_eq!(calls[pos], from[pos], "{name} at {pos}");
      }
    }
    if name == "A" {
      assert_eq!("NNR-N", observed.as_str());
      assert_eq!("ACG-N", calls.as_str());
    } else if !node.is_leaf() {
      assert_eq!(calls, observed);
    }
  }
  Ok(())
}

#[test]
fn test_resolved_history_coverage_matches_descendant_observations() -> Result<(), Report> {
  let parsed = nwk_read(TREE.as_bytes())?;
  let graph = &parsed.graph;
  let (_, sparse) = run_sparse_marginal_with_newick(TREE, DATA, &make_nonuniform_gtr()?)?;
  let schedule = GraphSchedule::new(graph)?;
  let mut covered = NodeMap::<Vec<bool>>::new();
  for &key in schedule.postorder() {
    let mask = match &parsed.names[key] {
      "A" | "B" => vec![false, false, true, false, false],
      "C" | "D" => vec![true, true, true, true, false],
      _ => (0..5)
        .map(|p| schedule.children(key).iter().any(|&(child, _)| covered[&child][p]))
        .collect(),
    };
    if let Some((_, edge)) = graph.node_parent(key)? {
      let missing = &sparse.partition.obs_nodes[&key].ranges.non_char;
      for (pos, &has_data) in mask.iter().enumerate() {
        assert_ne!(range_contains(missing, pos), has_data);
      }
      assert!(sparse.edges.estimates[&edge].iter().all(|s| mask[s.pos()]));
    }
    covered.insert(key, mask);
  }
  Ok(())
}

#[test]
fn test_resolved_history_missing_length_does_not_increase_explicit_sites() -> Result<(), Report> {
  let mut sizes = Vec::new();
  for n in [16, 16_000] {
    let missing = "N".repeat(n);
    let known = "A".repeat(n);
    let data = format!(">A\n{missing}G\n>B\n{missing}G\n>C\n{known}A\n>D\n{known}A\n");
    let (_, part) = run_sparse_marginal_with_newick(TREE, &data, &make_nonuniform_gtr()?)?;
    sizes.push((
      part
        .node_states
        .values()
        .map(|s| s.profile.variable.len() + s.map_changes.len())
        .sum::<usize>(),
      part.edges.estimates.values().map(Vec::len).sum::<usize>(),
    ));
  }
  assert_eq!(sizes[0], sizes[1]);
  Ok(())
}

#[test]
fn test_resolved_history_dense_oracle() -> Result<(), Report> {
  let tree = "((A:0.01,B:0.01)X:10,C:0.001,D:0.001,E:8)R;";
  let data = ">A\nNNRAN\n>B\nNNGAN\n>C\nNCGAN\n>D\nNCGAN\n>E\nACGAN\n";
  let model = make_nonuniform_gtr()?;
  let parsed = nwk_read(tree.as_bytes())?;
  let graph = &parsed.graph;
  let schedule = GraphSchedule::new(graph)?;
  let (ll, sparse) = run_sparse_marginal_with_newick(tree, data, &model)?;
  let (expected_ll, dense) = run_dense_marginal_with_newick(tree, data, &model)?;
  treetime_utils::pretty_assert_abs_diff_eq!(ll, expected_ll, epsilon = 1e-8);
  let (differences, compared) = fitch_distance(&sparse, &schedule)?;
  assert_eq!(1, differences, "among {compared} comparable residues");
  let mut oracle = NodeMap::<Seq>::new();
  for &key in schedule.preorder() {
    let seq = dense.partition.node_sequence(graph, &dense.node_states, true, key)?;
    if let Some((parent, edge)) = graph.node_parent(key)? {
      assert_eq!(seq[4].to_string(), "N");
      let expected = crate::seq::mutation::sequence_subs(&oracle[&parent], &seq, &sparse.partition.alphabet, false)?;
      assert_eq!(
        expected, sparse.edges.estimates[&edge],
        "edge to {}",
        &parsed.names[key]
      );
    } else {
      assert_eq!("A", sparse.partition.root_sequence[0].to_string());
      assert_eq!("T", seq[0].to_string());
    }
    let replayed = History::Marginal(&sparse).sequence(&schedule, key, true)?;
    assert_eq!(replayed, seq, "node {}", &parsed.names[key]);
    oracle.insert(key, seq);
  }
  Ok(())
}

#[test]
fn test_resolved_history_output_modes_use_the_same_estimates() -> Result<(), Report> {
  let parsed = nwk_read(TREE.as_bytes())?;
  let graph = &parsed.graph;
  let (_, sparse) = run_sparse_marginal_with_newick(TREE, DATA, &make_nonuniform_gtr()?)?;
  let part = MarginalReconstruction::Sparse(sparse);
  for impute in [true, false] {
    for report in [true, false] {
      DESCENDANT_SEQUENCES.set(0);
      let only = part.stream_sequences(
        graph,
        impute,
        SeqTrack::Nuc(1),
        StreamOptions {
          include_leaves: false,
          report_unknown: report,
        },
        None,
      )?;
      assert_eq!(0, DESCENDANT_SEQUENCES.get());
      for leaves in [true, false] {
        let mut sink = RecordingSeqSink::default();
        let both = part.stream_sequences(
          graph,
          impute,
          SeqTrack::Nuc(1),
          StreamOptions {
            include_leaves: leaves,
            report_unknown: report,
          },
          Some(SeqStream::new(&mut sink, &parsed.names)),
        )?;
        assert_eq!(only.root_sequence, both.root_sequence);
        assert_eq!(only.edge_mutations, both.edge_mutations);
        assert!(DESCENDANT_SEQUENCES.get() > 0);
        for (key, emitted, seq) in sink.items {
          assert_eq!(emitted, leaves || !graph.is_leaf(key));
          if &parsed.names[key] == "A" {
            assert_eq!(seq.as_str(), if impute { "ACG-N" } else { "NNR-N" });
          }
        }
      }
    }
  }
  Ok(())
}

#[test]
fn test_resolved_history_fitch_replays_parent_before_restoring_observations() -> Result<(), Report> {
  use crate::cancel::NoopCancel;
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::test_utils::{NUC_ALPHABET, leaf_seq_inputs};
  use treetime_io::fasta::fasta_read;
  use treetime_primitives::AlignmentRecord;
  let parsed = nwk_read(TREE.as_bytes())?;
  let graph = &parsed.graph;
  let schedule = GraphSchedule::new(graph)?;
  let aln = fasta_read(DATA.as_bytes(), &*NUC_ALPHABET)?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();
  let part = create_fitch_partition(
    graph,
    NUC_ALPHABET.clone(),
    leaf_seq_inputs(graph, &parsed.names, aln),
    &NoopCancel,
  )?;
  let history = History::Fitch(&part);
  for &key in schedule.preorder() {
    let calls = history.sequence(&schedule, key, true)?;
    if &parsed.names[key] == "A" {
      assert_eq!("ACG-N", calls.as_str());
    }
    if let Some((parent, edge)) = graph.node_parent(key)? {
      let from = history.sequence(&schedule, parent, true)?;
      assert_eq!(
        crate::seq::mutation::sequence_subs(&from, &calls, &part.alphabet, false)?,
        history.edge(edge)?.subs
      );
    }
  }
  for &key in schedule.preorder() {
    if &parsed.names[key] == "A" {
      assert_eq!("NNR-N", history.sequence(&schedule, key, false)?.as_str());
    }
    if &parsed.names[key] == "X" {
      assert!(history.sequence(&schedule, key, false)?.as_str().starts_with("AC"));
    }
  }
  Ok(())
}

#[test]
fn test_resolved_history_imputed_sites_inherit_a_sampled_root_through_a_missing_clade() -> Result<(), Report> {
  let tree = "((A:1,B:1)X:1,C:1)R;";
  let parsed = nwk_read(tree.as_bytes())?;
  let graph = &parsed.graph;
  let data = ">A\nANA\n>B\nANA\n>C\nAAA\n";
  let (_, sparse) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
  let root = graph.root_key()?;
  let tip = find_node_key_by_name(graph, &parsed.names, "A").expect("tip exists");
  let sampled = keymap! { root => Seq::try_from_str("ACA")? };
  let part = AncestralPartition::Marginal {
    reconstruction: MarginalReconstruction::Sparse(sparse),
    sampled,
    impute: true,
  };
  assert_eq!("ACA", part.node_sequence(graph, tip)?.as_str());
  Ok(())
}

#[test]
fn test_resolved_history_missing_tip_inherits_a_parent_deletion() -> Result<(), Report> {
  let tree = "((A:0.3,B:0.4)AB:0.2,(C:0.35,(D:0.25,E:0.3)DE:0.2)CDE:0.25)root;";
  let data = ">A\nANA\n>B\nA-A\n>C\nA-A\n>D\nA-A\n>E\nAAA\n";
  let parsed = nwk_read(tree.as_bytes())?;
  let schedule = GraphSchedule::new(&parsed.graph)?;
  let (_, sparse) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
  let history = History::Marginal(&sparse);
  let parent = find_node_key_by_name(&parsed.graph, &parsed.names, "AB").expect("node exists");
  let tip = find_node_key_by_name(&parsed.graph, &parsed.names, "A").expect("node exists");
  assert_eq!("A-A", history.sequence(&schedule, parent, true)?.as_str());
  assert_eq!("A-A", history.sequence(&schedule, tip, true)?.as_str());
  Ok(())
}

#[rstest::rstest]
#[case::observed(false, "-2R")]
#[case::imputed(true, "-2A")]
fn test_resolved_history_tip_insertion_carries_the_reported_letters(
  #[case] impute: bool,
  #[case] expected: &str,
) -> Result<(), Report> {
  use crate::cancel::NoopCancel;
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::seq::mutation::{PositionBase, mutation_strings};
  use crate::test_utils::{NUC_ALPHABET, leaf_seq_inputs};
  use treetime_io::fasta::fasta_read;
  use treetime_primitives::AlignmentRecord;
  let parsed = nwk_read(b"((A:0.1,B:0.1)X:0.1,C:0.1)R;".as_slice())?;
  let graph = &parsed.graph;
  let aln = fasta_read(b">A\nARA\n>B\nA-A\n>C\nA-A\n".as_slice(), &*NUC_ALPHABET)?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();
  let part = create_fitch_partition(
    graph,
    NUC_ALPHABET.clone(),
    leaf_seq_inputs(graph, &parsed.names, aln),
    &NoopCancel,
  )?;
  let result = History::Fitch(&part).stream(
    graph,
    impute,
    SeqTrack::Nuc(1),
    StreamOptions {
      include_leaves: true,
      report_unknown: true,
    },
    None,
  )?;
  let edge = crate::test_utils::find_edge_key(graph, &parsed.names, "X", "A").expect("edge exists");
  let labels = mutation_strings(result.edge_mutations[&edge].iter().map(|m| &m.event), PositionBase::One)?;
  assert_eq!(vec![expected], labels);
  Ok(())
}

#[rstest::rstest]
#[case::deletions("((A:1.0,B:0.001)X:0.1,C:0.1,D:0.1,E:0.1)R;", 3)]
#[case::insertion("(((A:1.0,B:0.001)X:0.1,C:0.1)Y:0.1,D:0.1,E:0.1)R;", 1)]
fn test_resolved_history_indels_use_inferred_letters(
  #[case] tree: &str,
  #[case] expected: usize,
) -> Result<(), Report> {
  let data = ">A\nAAA\n>B\nAGA\n>C\nA-A\n>D\nA-A\n>E\nA-A\n";
  let graph = nwk_read(tree.as_bytes())?.graph;
  let schedule = GraphSchedule::new(&graph)?;
  let (_, part) = run_sparse_marginal_with_newick(tree, data, &make_nonuniform_gtr()?)?;
  let history = History::Marginal(&part);
  let mut corrected = 0;
  for edge in graph.get_edges() {
    let edits = history.edge(edge.key())?;
    let parent = history.sequence(&schedule, edge.source(), true)?;
    let child = history.sequence(&schedule, edge.target(), true)?;
    for (indel, original) in edits.indels.iter().zip(&part.partition.obs_edges[&edge.key()].indels) {
      let sequence = if indel.is_deletion() { &parent } else { &child };
      let (start, end) = indel.range;
      assert_eq!(indel.seq.as_slice(), &sequence[start..end]);
      corrected += usize::from(indel.seq != original.seq);
    }
  }
  assert_eq!(corrected, expected);
  Ok(())
}

#[test]
fn test_resolved_history_single_tip_has_no_edges() -> Result<(), Report> {
  let tree = "A;";
  let graph = nwk_read(tree.as_bytes())?.graph;
  let (_, part) = run_sparse_marginal_with_newick(tree, ">A\nACGT\n", &make_nonuniform_gtr()?)?;
  let result = MarginalReconstruction::Sparse(part).stream_sequences(
    &graph,
    false,
    SeqTrack::Nuc(1),
    StreamOptions {
      include_leaves: false,
      report_unknown: true,
    },
    None,
  )?;
  assert!(result.edge_mutations.is_empty());
  assert_eq!("ACGT", result.root_sequence.as_str());
  Ok(())
}

#[rstest::rstest]
#[case::sparse(Representation::Sparse)]
#[case::dense(Representation::Dense)]
#[trace]
fn test_resolved_history_single_tip_reports_the_states_that_its_prior_keeps_plausible(
  #[case] representation: Representation,
) -> Result<(), Report> {
  let (tree, data) = ("A;", ">A\nARA\n");
  let graph = nwk_read(tree.as_bytes())?.graph;
  let key = graph.root_key()?;
  let model = make_nonuniform_gtr()?;
  let reconstruction = match representation {
    Representation::Sparse => MarginalReconstruction::Sparse(run_sparse_marginal_with_newick(tree, data, &model)?.1),
    Representation::Dense => MarginalReconstruction::Dense(run_dense_marginal_with_newick(tree, data, &model)?.1),
  };
  let calls =
    |impute| -> Result<String, Report> { Ok(reconstruction.node_sequence(&graph, impute, key)?.as_str().to_owned()) };
  let codes = |threshold| -> Result<Vec<(usize, String)>, Report> {
    let sites = reconstruction.node_ambiguity(&graph, true, key, AmbiguityThreshold::new(threshold)?)?;
    Ok(sites.iter().map(|(&pos, code)| (pos, code.to_string())).collect())
  };

  let expected = (o!("AAA"), o!("ARA"), vec![(1, o!("R"))], vec![]);
  assert_eq!(expected, (calls(true)?, calls(false)?, codes(0.2)?, codes(0.1)?));
  Ok(())
}

#[test]
fn test_resolved_history_split_observations_and_masked_edits() -> Result<(), Report> {
  use crate::partition::alignment_sequences::{ImputedReconstruction, stream_alignment_sequences};
  use crate::partition::assembly::alignment_groups;
  use crate::partition::marginal::reconstruction::ReconstructionRef;
  use crate::partition::resolve::PartitionLayout;
  use crate::seq::mutation::{MutationEvent, PositionBase, mutation_strings};
  use crate::seq::sink::{SeqItem, SeqSink};
  struct InternalOnly(usize);
  impl SeqSink for InternalOnly {
    fn needs_unemitted(&self, _: SeqTrack<'_>) -> bool {
      false
    }
    fn emit(&mut self, item: SeqItem<'_>) -> Result<(), Report> {
      assert!(item.emitted);
      assert_eq!("CCCC", item.seq.as_str());
      self.0 += 1;
      Ok(())
    }
  }

  let tree = "(A:0.01,B:0.001,C:0.001)R;";
  let parsed = nwk_read(tree.as_bytes())?;
  let graph = &parsed.graph;
  let key = graph
    .get_leaves()
    .find(|n| &parsed.names[n.key()] == "A")
    .unwrap()
    .key();
  let (_, edge) = graph.node_parent(key)?.unwrap();
  let model = make_nonuniform_gtr()?;
  let (_, odd) = run_sparse_marginal_with_newick(tree, ">A\nRN\n>B\nCC\n>C\nCC\n", &model)?;
  let (_, even) = run_sparse_marginal_with_newick(tree, ">A\nNT\n>B\nCC\n>C\nCC\n", &model)?;
  let layouts = [
    PartitionLayout {
      columns: vec![0, 2],
      ..PartitionLayout::whole(1, 2)
    },
    PartitionLayout {
      number: 2,
      columns: vec![1, 3],
      ..PartitionLayout::whole(1, 2)
    },
  ];
  let group = &alignment_groups(layouts.iter().map(|layout| (Some(layout), 2)))?[0];
  for impute in [false, true] {
    let parts = [&odd, &even].map(|part| ImputedReconstruction {
      reconstruction: ReconstructionRef::Sparse(part),
      impute,
    });
    for report_unknown in [false, true] {
      let options = StreamOptions {
        include_leaves: false,
        report_unknown,
      };
      let mut sink = InternalOnly(0);
      DESCENDANT_SEQUENCES.set(0);
      let result = stream_alignment_sequences(
        graph,
        group,
        &parts,
        options,
        Some(SeqStream::new(&mut sink, &parsed.names)),
      )?;
      let only = stream_alignment_sequences(graph, group, &parts, options, None)?;
      assert_eq!(1, sink.0);
      assert_eq!(0, DESCENDANT_SEQUENCES.get());
      assert_eq!(result.edge_mutations, only.edge_mutations);
      let calls = &result.edge_mutations[&edge];
      assert_eq!(2, result.edge_mutation_counts[&edge]);
      if !impute {
        let labels = mutation_strings(calls.iter().map(|m| &m.event), PositionBase::One)?;
        if report_unknown {
          assert_eq!(&["C1R", "C2N", "C3N", "C4T"], labels.as_slice());
          assert!(matches!(calls[1].event, MutationEvent::UnknownRun(_)));
        } else {
          assert_eq!(&["C1R", "C4T"], labels.as_slice());
        }
      }
    }
  }
  Ok(())
}

#[test]
fn inherited_output_follows_the_source_call_in_both_representations() -> Result<(), Report> {
  use crate::partition::marginal::sample::SampleMode;
  use treetime_utils::sync::random::get_random_number_generator;
  let tree = "((A:1,B:1)X:10,C:0.001)R;";
  let data = ">A\nANNN\n>B\nANNN\n>C\nARAN\n";
  let model = make_nonuniform_gtr()?;
  let parsed = nwk_read(tree.as_bytes())?;
  let graph = &parsed.graph;
  let key = |name| find_node_key_by_name(graph, &parsed.names, name).unwrap();
  let root = key("R");
  let x = key("X");
  let tip = key("A");
  let threshold = AmbiguityThreshold::new(0.2)?;
  for reconstruction in [
    MarginalReconstruction::Dense(run_dense_marginal_with_newick(tree, data, &model)?.1),
    MarginalReconstruction::Sparse(run_sparse_marginal_with_newick(tree, data, &model)?.1),
  ] {
    for mode in [SampleMode::Argmax, SampleMode::Root, SampleMode::All] {
      let sampled = reconstruction.sample_sequences(graph, mode, &mut get_random_number_generator(41))?;
      if mode == SampleMode::All {
        assert_eq!(&sampled[&root][1..4], &sampled[&x][1..4]);
      }
      for impute in [false, true] {
        let part = AncestralPartition::Marginal {
          reconstruction: reconstruction.clone(),
          sampled: sampled.clone(),
          impute,
        };
        let source = part.node_sequence(graph, root)?;
        assert_eq!("N", source[3].to_string());
        let codes = part.node_ambiguity(graph, root, threshold)?;
        assert_eq!(mode == SampleMode::Argmax, codes.contains_key(&1));
        assert!(!codes.contains_key(&3));
        for node in [x, tip] {
          let seq = part.node_sequence(graph, node)?;
          let inherited = part.node_ambiguity(graph, node, threshold)?;
          if node == tip && !impute {
            assert_eq!("ANNN", seq.as_str());
            assert!(inherited.is_empty());
          } else {
            assert_eq!(&source[1..4], &seq[1..4]);
            for pos in 1..4 {
              assert_eq!(codes.get(&pos), inherited.get(&pos));
            }
          }
        }
      }
    }
  }
  Ok(())
}
