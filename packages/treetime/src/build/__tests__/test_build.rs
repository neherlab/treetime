#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::evaluate::{TreeWithCounts, compare_splits, fitch_edge_counts, missed_splits};
  use crate::build::pipeline::{BuildParams, BuiltMat, InitialTree, SampleOrder, build_mat, mat_to_tree};
  use crate::build::query::Query;
  use crate::build::rebuild::RebuildParams;
  use crate::test_utils::{CaseSpec, ModelFamily};
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rand::RngExt;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::NodeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_primitives::{AsciiChar, Seq};
  use treetime_simulation::coalescent::SampleBatch;
  use treetime_simulation::observe::{TipObservation, observe_tips};
  use treetime_simulation::tc_schedule::TcSchedule;
  use treetime_utils::sync::random::get_random_number_generator;

  const A: AsciiChar = AsciiChar::from_byte_unchecked(b'A');
  const C: AsciiChar = AsciiChar::from_byte_unchecked(b'C');

  struct PerfectPhylogeny {
    graph: Graph,
    names: NodeNames,
    sample_names: Vec<String>,
    seqs: Vec<Seq>,
    variable_mutations: usize,
  }

  fn perfect_phylogeny(n_tips: usize, seed: u64) -> Result<PerfectPhylogeny, Report> {
    let mut rng = get_random_number_generator(seed);
    let mut graph = Graph::new();
    let root = graph.add_node();
    let first = graph.add_node();
    let mut edges = vec![graph.add_edge(root, first)?];
    let mut tips = vec![first];
    while tips.len() < n_tips {
      let edge = edges.swap_remove(rng.random_range(0..edges.len()));
      let (parent, child) = graph.edge_endpoints(edge)?;
      graph.remove_edge(edge)?;
      let node = graph.add_node();
      let tip = graph.add_node();
      edges.extend([
        graph.add_edge(parent, node)?,
        graph.add_edge(node, child)?,
        graph.add_edge(node, tip)?,
      ]);
      tips.push(tip);
    }
    graph.build()?;

    let mut positions: BTreeMap<GraphNodeKey, Vec<usize>> = BTreeMap::new();
    let mut length = 0;
    let mut variable_mutations = 0;
    for edge in graph.get_edges() {
      let count = rng.random_range(1..=3);
      positions.insert(edge.target(), (length..length + count).collect());
      length += count;
      if edge.source() != root {
        variable_mutations += count;
      }
    }
    let seqs = tips
      .iter()
      .map(|&tip| {
        let mut seq: Seq = std::iter::repeat_n(A, length).collect();
        let mut node = tip;
        while let Some((parent, _)) = graph.node_parent(node)? {
          for &pos in &positions[&node] {
            seq[pos] = C;
          }
          node = parent;
        }
        Ok(seq)
      })
      .collect::<Result<Vec<_>, Report>>()?;
    let sample_names = (0..tips.len()).map(|i| format!("t{i}")).collect_vec();
    let input_names = izip_names(&tips, &sample_names);
    let names = NodeNames::from_input(input_names, &graph)?.names;
    Ok(PerfectPhylogeny {
      graph,
      names,
      sample_names,
      seqs,
      variable_mutations,
    })
  }

  fn izip_names(tips: &[GraphNodeKey], names: &[String]) -> NodeMap<Option<String>> {
    tips.iter().copied().zip(names.iter().cloned().map(Some)).collect()
  }

  fn rebuilding_params(batch_size: usize) -> BuildParams {
    BuildParams {
      rebuild: Some(RebuildParams {
        radius: 3,
        max_leaves: 16,
        orders: 3,
      }),
      ..refreshing_params(batch_size)
    }
  }

  fn ordered_params(order: SampleOrder) -> BuildParams {
    BuildParams {
      order,
      ..refreshing_params(8)
    }
  }

  fn nj_params(top_hits: Option<usize>) -> BuildParams {
    BuildParams {
      initial: InitialTree::NeighborJoining { top_hits },
      ..refreshing_params(8)
    }
  }

  fn exhaustive_params(batch_size: usize) -> BuildParams {
    BuildParams {
      batch_size,
      order: SampleOrder::Input,
      spr_rounds: 3,
      fitch_refresh: false,
      rebuild: None,
      initial: InitialTree::Placement,
    }
  }

  fn refreshing_params(batch_size: usize) -> BuildParams {
    BuildParams {
      fitch_refresh: true,
      ..exhaustive_params(batch_size)
    }
  }

  fn assert_samples_reproduced(built: &BuiltMat, seqs: &[Seq]) {
    let alphabet = Alphabet::default();
    let mat = &built.mat;
    assert_eq!(mat.samples().len(), seqs.len());
    for (&leaf, &sample) in mat.samples() {
      let query = Query::from_seq(&seqs[sample], mat.reference(), &alphabet);
      let missing_subs = mat.subs_to_query(&mat.node_state(leaf), &query).unwrap();
      assert_eq!(missing_subs, vec![], "sample {sample}");
    }
    let recount: usize = mat
      .graph()
      .get_edges()
      .map(|edge| mat.edge_subs(edge.key()).len())
      .sum();
    assert_eq!(recount, mat.parsimony());
  }

  #[rstest]
  #[case::exhaustive_one_by_one(exhaustive_params(1))]
  #[case::exhaustive_batches(exhaustive_params(8))]
  #[case::refreshing(refreshing_params(8))]
  #[case::rebuilding(rebuilding_params(8))]
  #[case::random_order(ordered_params(SampleOrder::Random { seed: 3 }))]
  #[case::neighbor_joining(nj_params(None))]
  #[case::neighbor_joining_full_top_hits(nj_params(Some(1000)))]
  fn test_build_recovers_perfect_phylogeny(#[case] params: BuildParams) -> Result<(), Report> {
    let alphabet = Alphabet::default();
    for seed in 0..5 {
      let truth = perfect_phylogeny(60, seed)?;
      let built = build_mat(&truth.seqs, &alphabet, &params)?;
      assert_samples_reproduced(&built, &truth.seqs);
      assert_eq!(built.stats.placement_parsimony, truth.variable_mutations, "seed {seed}");
      assert_eq!(built.stats.final_parsimony, truth.variable_mutations, "seed {seed}");

      let tree = mat_to_tree(built.mat, &truth.sample_names)?;
      let seqs = izip_seqs(&truth.sample_names, &truth.seqs);
      let built_counts = fitch_edge_counts(&tree.graph, &tree.names, &seqs, &alphabet)?;
      let true_counts = fitch_edge_counts(&truth.graph, &truth.names, &seqs, &alphabet)?;
      let splits = compare_splits(
        &TreeWithCounts {
          graph: &tree.graph,
          names: &tree.names,
          edge_counts: &built_counts,
        },
        &TreeWithCounts {
          graph: &truth.graph,
          names: &truth.names,
          edge_counts: &true_counts,
        },
      )?;
      assert_eq!((splits.only_first, splits.only_second), (0, 0), "seed {seed}");
      assert_eq!(splits.shared, 60 - 3, "seed {seed}");
    }
    Ok(())
  }

  fn izip_seqs<'a>(names: &'a [String], seqs: &'a [Seq]) -> BTreeMap<&'a str, &'a Seq> {
    names.iter().map(String::as_str).zip(seqs).collect()
  }

  #[rstest]
  #[case::exhaustive(exhaustive_params(4))]
  #[case::refreshing(refreshing_params(4))]
  #[case::rebuilding(rebuilding_params(4))]
  fn test_build_keeps_mat_consistent_with_homoplasy_and_missing_data(
    #[case] params: BuildParams,
  ) -> Result<(), Report> {
    let alphabet = Alphabet::default();
    for seed in 0..3 {
      let spec = CaseSpec {
        seed,
        sampling: (0..8)
          .map(|i| SampleBatch {
            tau: f64::from(i) * 0.25,
            count: 12,
          })
          .collect(),
        schedule: TcSchedule::constant(2.0)?,
        model: ModelFamily::Jc69,
        mu: 2e-2,
        length: 800,
      };
      let case = spec.simulate()?;
      let mut rng = get_random_number_generator(seed);
      let observation = TipObservation {
        ambiguity_rate: 0.01,
        unknown_run_rate: 0.3,
        unknown_run_lengths: 10..=80,
      };
      let observed = observe_tips(&case.tree.graph, &case.sequences.sequences, &observation, &mut rng)?;
      let (sample_names, seqs): (Vec<String>, Vec<Seq>) = case
        .tree
        .graph
        .get_leaves()
        .map(|leaf| (case.tree.names[leaf.key()].to_owned(), observed[&leaf.key()].clone()))
        .unzip();

      let built = build_mat(&seqs, &alphabet, &params)?;
      assert_samples_reproduced(&built, &seqs);
      assert!(built.stats.final_parsimony <= built.stats.placement_parsimony);

      let final_parsimony = built.stats.final_parsimony;
      let tree = mat_to_tree(built.mat, &sample_names)?;
      let named = izip_seqs(&sample_names, &seqs);
      let fitch: usize = fitch_edge_counts(&tree.graph, &tree.names, &named, &alphabet)?
        .values()
        .sum();
      assert!(
        fitch <= final_parsimony,
        "seed {seed}: Fitch {fitch} > MAT {final_parsimony}"
      );
    }
    Ok(())
  }

  #[test]
  fn test_missed_splits_report_one_tip_moved_by_one_branch() -> Result<(), Report> {
    let reference = treetime_io::nwk::nwk_read(b"((((A,B),C),D),(E,F));".as_slice())?;
    let built = treetime_io::nwk::nwk_read(b"((((A,C),B),D),(E,F));".as_slice())?;
    let ones = |graph: &Graph| {
      graph
        .get_edges()
        .map(|edge| (edge.key(), 1))
        .collect::<BTreeMap<_, _>>()
    };
    let (reference_counts, built_counts) = (ones(&reference.graph), ones(&built.graph));
    let missed = missed_splits(
      &TreeWithCounts {
        graph: &built.graph,
        names: &built.names,
        edge_counts: &built_counts,
      },
      &TreeWithCounts {
        graph: &reference.graph,
        names: &reference.names,
        edge_counts: &reference_counts,
      },
    )?;
    assert_eq!(missed.len(), 1);
    assert!(missed[0].conflicting);
    assert_eq!(missed[0].side, 2);
    assert_eq!(
      missed[0].misplaced.iter().map(|tip| tip.branches).collect_vec(),
      vec![1]
    );
    Ok(())
  }

  #[rstest]
  #[case::exhaustive(None)]
  #[case::top_hits(Some(3))]
  fn test_neighbor_joining_recovers_the_splits_of_an_additive_metric(
    #[case] top_hits: Option<usize>,
  ) -> Result<(), Report> {
    let truth = treetime_io::nwk::nwk_read(b"(((t0:1,t1:2):3,t2:1):2,(t3:2,(t4:1,t5:1):4):1);".as_slice())?;
    let tips = (0..6).map(|i| format!("t{i}")).collect_vec();
    let key = |name: &str| {
      truth
        .graph
        .get_leaves()
        .find(|leaf| &truth.names[leaf.key()] == name)
        .map(|leaf| leaf.key())
    };
    let depth = |mut node| {
      let mut path = vec![];
      while let Ok(Some((parent, edge))) = truth.graph.node_parent(node) {
        path.push((node, truth.branch_lengths[&edge].unwrap_or(0.0)));
        node = parent;
      }
      path
    };
    let keys = tips
      .iter()
      .map(|name| key(name).ok_or_else(|| crate::make_report!("Tip {name} not found")))
      .collect::<Result<Vec<_>, Report>>()?;
    let mut distances = vec![0.0; 36];
    for (i, &a) in keys.iter().enumerate() {
      for (j, &b) in keys.iter().enumerate() {
        let (pa, pb) = (depth(a), depth(b));
        let shared: f64 = pa
          .iter()
          .filter(|(node, _)| pb.iter().any(|(other, _)| other == node))
          .map(|(_, length)| length)
          .sum();
        let total = |path: &[(GraphNodeKey, f64)]| path.iter().map(|(_, length)| length).sum::<f64>();
        distances[i * 6 + j] = total(&pa) + total(&pb) - 2.0 * shared;
      }
    }
    let (graph, samples) = crate::build::nj::neighbor_joining(&distances, 6, top_hits)?;
    let names = NodeNames::from_input(
      samples
        .iter()
        .map(|(&node, &sample)| (node, Some(tips[sample].clone())))
        .collect(),
      &graph,
    )?
    .names;
    let ones = |graph: &Graph| {
      graph
        .get_edges()
        .map(|edge| (edge.key(), 1))
        .collect::<BTreeMap<_, _>>()
    };
    let (built_counts, true_counts) = (ones(&graph), ones(&truth.graph));
    let splits = compare_splits(
      &TreeWithCounts {
        graph: &graph,
        names: &names,
        edge_counts: &built_counts,
      },
      &TreeWithCounts {
        graph: &truth.graph,
        names: &truth.names,
        edge_counts: &true_counts,
      },
    )?;
    assert_eq!((splits.only_first, splits.only_second, splits.shared), (0, 0, 3));
    Ok(())
  }
}
