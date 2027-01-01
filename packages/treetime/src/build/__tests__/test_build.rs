#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::build::build_tree::{
    TreeBuildProvenance, TreeBuildRequest, build_tree, build_tree_streamed, build_tree_with_partitions,
  };
  use crate::build::error::TreeBuildError;
  use crate::build::library_params::cmaple::CmapleArgs;
  use crate::build::library_params::fasttree::FasttreeArgs;
  use crate::build::library_params::iqtree::IqtreeArgs;
  use crate::build::library_params::raxml_ng::{RaxmlNgArgs, RaxmlNgDuplicates, RaxmlNgPreset, RaxmlNgUndetermined};
  use crate::build::method::{MethodArgs, MethodParams};
  use crate::build::monitor::Phase;
  use crate::build::nj::neighbor_joining;
  use crate::build::params::{
    NativeNjArgs, NativeNjParams, NativeParsimonyArgs, NativeParsimonyParams, ParsimonyScoring, PlacementOrder,
  };
  use crate::cancel::NoopCancel;
  use crate::error::OperationError;
  use crate::gtr::get_gtr::GtrModel;
  use crate::o;
  use crate::partition::resolve::{PartitionLayout, PartitionOrigin, PartitionPlan};
  use crate::progress::NoopProgress;
  use crate::vec_of_owned;
  use eyre::Report;
  use helpers::Method;
  use itertools::Itertools;
  use maplit::btreeset;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeSet;
  use std::io;
  use treetime_graph::node_names::NodeNames;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::Seq;
  use treetime_utils::assert_error;

  #[test]
  fn test_build_distinguishes_a_read_failure_from_invalid_records() {
    let build = |record| {
      build_tree_streamed(
        [record],
        &Alphabet::default(),
        &MethodArgs::NativeNj(NativeNjArgs::default()),
        1,
        &NoopCancel,
        &NoopProgress,
        &NoopProgress,
      )
    };
    let read = Report::new(io::Error::other("read interrupted")).wrap_err("alignment");
    let Err(OperationError::SourceFailed(error)) = build(Err(read)) else {
      panic!("the stream failed while reading the alignment");
    };
    assert_eq!("read interrupted", error.root_cause().to_string());
    let Err(OperationError::InvalidInput(error)) = build(Ok((o!("a"), Seq::try_from_str("AC").unwrap()))) else {
      panic!("a single record cannot form a tree");
    };
    assert!(matches!(
      error.downcast_ref::<TreeBuildError>(),
      Some(TreeBuildError::TooFewSequences { count: 1 })
    ));
  }

  #[rstest]
  #[case::native_parsimony(Method::Parsimony(NativeParsimonyParams::default()))]
  #[case::native_parsimony_without_refresh_and_rebuilds(Method::Parsimony(NativeParsimonyParams {
    order: PlacementOrder::Input,
    batch_size: 1,
    spr_rounds: 3,
    fitch_refresh: false,
    rebuild_radius: 0,
    ..NativeParsimonyParams::default()
  }))]
  #[case::native_nj(Method::NeighborJoining(NativeNjParams::default()))]
  fn test_build_recovers_perfect_phylogeny(#[case] method: Method, #[values(0, 1, 2)] seed: u64) -> Result<(), Report> {
    let truth = helpers::perfect_phylogeny(60, seed)?;
    let tree = method.build(&truth.seqs, &truth.sample_names, seed)?;
    let expected_parsimony = truth.variable_mutations;
    assert_eq!(expected_parsimony, tree.stats.final_parsimony);
    let expected_splits = helpers::SplitComparison {
      shared: 60 - 3,
      only_built: 0,
      only_truth: 0,
    };
    let splits = helpers::compare_splits(&tree.tree.graph, &tree.tree.names, &truth.graph, &truth.names)?;
    assert_eq!(expected_splits, splits);
    Ok(())
  }

  #[test]
  fn test_neighbor_joining_recovers_the_splits_of_an_additive_metric() -> Result<(), Report> {
    let truth = nwk_read(b"(((t0:1,t1:2):3,t2:1):2,(t3:2,(t4:1,t5:1):4):1);".as_slice())?;
    let tips = (0..6).map(|i| format!("t{i}")).collect_vec();
    let keys = tips
      .iter()
      .map(|name| helpers::tip_key(&truth.graph, &truth.names, name))
      .collect::<Result<Vec<_>, Report>>()?;
    let distances = keys
      .iter()
      .cartesian_product(&keys)
      .map(|(&a, &b)| helpers::path_length(&truth.graph, &truth.branch_lengths, a, b))
      .collect::<Result<Vec<_>, Report>>()?;
    let (graph, samples) = neighbor_joining(distances, 6, 3, &Phase::silent(&NoopCancel))?;
    let names = NodeNames::from_input(
      samples
        .iter()
        .map(|(&node, &sample)| (node, Some(tips[sample].clone())))
        .collect(),
      &graph,
    )?
    .names;
    let expected = helpers::SplitComparison {
      shared: 3,
      only_built: 0,
      only_truth: 0,
    };
    let splits = helpers::compare_splits(&graph, &names, &truth.graph, &truth.names)?;
    assert_eq!(expected, splits);
    Ok(())
  }

  #[rstest]
  #[case::native_parsimony(
    MethodArgs::NativeParsimony(NativeParsimonyArgs {
      spr_rounds: Some(3),
      ..NativeParsimonyArgs::default()
    }),
    MethodParams::NativeParsimony {
      parameters: NativeParsimonyParams {
        spr_rounds: 3,
        ..NativeParsimonyParams::default()
      }
    }
  )]
  #[case::native_nj(
    MethodArgs::NativeNj(NativeNjArgs {
      spr_rounds: Some(3),
      ..NativeNjArgs::default()
    }),
    MethodParams::NativeNj {
      parameters: NativeNjParams {
        spr_rounds: 3,
        ..NativeNjParams::default()
      }
    }
  )]
  fn test_build_tree_runs_the_requested_method_with_its_parameters(
    #[case] args: MethodArgs,
    #[case] parameters: MethodParams,
  ) -> Result<(), Report> {
    let truth = helpers::perfect_phylogeny(10, 1)?;
    let request = TreeBuildRequest {
      names: &truth.sample_names,
      seqs: &truth.seqs,
      alphabet: &Alphabet::default(),
      method: args,
      seed: 1,
    };
    let built = build_tree(request, &NoopCancel, &NoopProgress, &NoopProgress).map_err(OperationError::into_report)?;
    let expected_provenance = TreeBuildProvenance {
      library_version: o!(env!("CARGO_PKG_VERSION")),
      preset: o!("default"),
      parameters,
      seed: 1,
      library_seed: None,
      threads: 1,
    };
    assert_eq!(expected_provenance, built.provenance);
    let expected_tips: BTreeSet<&str> = truth.sample_names.iter().map(String::as_str).collect();
    let tips: BTreeSet<&str> = built
      .tree
      .graph
      .get_leaves()
      .map(|leaf| &built.tree.names[leaf.key()])
      .collect();
    assert_eq!(expected_tips, tips);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::empty_name(     ["t0", "",   "t2"], "Building a tree requires a name for every sequence, but the sequences at these positions of the alignment have an empty name: 2.")]
  #[case::duplicate_name( ["t0", "t1", "t0"], "Building a tree requires a distinct name for every sequence, but these names occur more than once in the alignment: t0.")]
  #[trace]
  fn test_build_tree_rejects_empty_and_duplicate_names(#[case] names: [&str; 3], #[case] expected: &str) -> Result<(), Report> {
    let truth = helpers::perfect_phylogeny(3, 1)?;
    let names = names.map(str::to_owned);
    let request = TreeBuildRequest {
      names: &names,
      seqs: &truth.seqs,
      alphabet: &Alphabet::default(),
      method: MethodArgs::NativeParsimony(NativeParsimonyArgs::default()),
      seed: 1,
    };
    let result = build_tree(request, &NoopCancel, &NoopProgress, &NoopProgress).map_err(OperationError::into_report);
    assert_error!(result, expected);
    Ok(())
  }

  #[rstest]
  #[case::cmaple(MethodArgs::Cmaple(CmapleArgs::default()))]
  #[case::iqtree(MethodArgs::Iqtree(IqtreeArgs::default()))]
  #[case::fasttree(MethodArgs::Fasttree(FasttreeArgs::default()))]
  #[case::raxml_ng(MethodArgs::RaxmlNg(Box::default()))]
  #[case::raxml8(MethodArgs::Raxml8(Box::default()))]
  #[case::veryfasttree(MethodArgs::Veryfasttree(Box::default()))]
  #[trace]
  fn test_library_build_keeps_names_with_special_characters(#[case] args: MethodArgs) -> Result<(), Report> {
    let names = vec_of_owned!["sample one", "hCoV-19/A (2):x", "c,3;[d]|e", "f'g\"h"];
    #[rustfmt::skip]
    let seqs = [
      "GTACCGCAACGTTGCAACGTCGCAACGTTGCAACGTTGCA",
      "GTACCGCAACGTTGCAACGTTATAACGTTGCAACGTTGCA",
      "ACGTTGCAACACCATAACGTTGCGGTATTGCAACGTTGCA",
      "ACGTTGCAACACCATAACGTTGCAACGCCATGGTGTTGCA",
    ]
    .map(Seq::try_from_str)
    .into_iter()
    .collect::<Result<Vec<_>, _>>()?;
    let method = args.method();
    let request = TreeBuildRequest {
      names: &names,
      seqs: &seqs,
      alphabet: &Alphabet::default(),
      method: args,
      seed: 1,
    };
    let actual = match build_tree(request, &NoopCancel, &NoopProgress, &NoopProgress) {
      Ok(built) => Ok(
        helpers::tip_pairs_by_distance(&built.tree)?
          .into_iter()
          .take(2)
          .collect::<BTreeSet<_>>(),
      ),
      Err(error) => match error.into_report().downcast::<TreeBuildError>()? {
        TreeBuildError::Unavailable { method, .. } => Err(method),
        other @ (TreeBuildError::NonNucleotideAlphabet { .. }
        | TreeBuildError::TooFewSequences { .. }
        | TreeBuildError::EmptyNames { .. }
        | TreeBuildError::DuplicateNames { .. }) => return Err(Report::new(other)),
      },
    };
    let pair = |a: usize, b: usize| btreeset! {names[a].clone(), names[b].clone()};
    let expected = if method.capability().available {
      Ok(btreeset! {pair(0, 1), pair(2, 3)})
    } else {
      Err(method)
    };
    assert_eq!(expected, actual);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::undetermined_remove(
    RaxmlNgArgs {
      preset: Some(RaxmlNgPreset::Fast),
      undetermined_sequences: Some(RaxmlNgUndetermined::Remove),
      ..RaxmlNgArgs::default()
    },
    "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",
    vec!["sample one", "hCoV-19/A (2):x", "c,3;[d]|e", "f'g\"h"]
  )]
  #[case::duplicate_remove(
    RaxmlNgArgs {
      preset: Some(RaxmlNgPreset::Fast),
      duplicate_sequences: Some(RaxmlNgDuplicates::Remove),
      ..RaxmlNgArgs::default()
    },
    "GTACCGCAACGTTGCAACGTCGCAACGTTGCAACGTTGCA",
    vec!["sample one", "hCoV-19/A (2):x", "c,3;[d]|e", "f'g\"h"]
  )]
  #[case::duplicate_regraft_control(
    RaxmlNgArgs {
      preset: Some(RaxmlNgPreset::Fast),
      duplicate_sequences: Some(RaxmlNgDuplicates::Regraft),
      ..RaxmlNgArgs::default()
    },
    "GTACCGCAACGTTGCAACGTCGCAACGTTGCAACGTTGCA",
    vec!["sample one", "hCoV-19/A (2):x", "NODE_0000000", "c,3;[d]|e", "f'g\"h"]
  )]
  #[trace]
  fn test_raxml_ng_remove_returns_retained_tips_and_skips_removed_internal_name(
    #[case] args: RaxmlNgArgs,
    #[case] middle_seq: &str,
    #[case] expected_tips: Vec<&str>,
  ) -> Result<(), Report> {
    let names = vec_of_owned!["sample one", "hCoV-19/A (2):x", "NODE_0000000", "c,3;[d]|e", "f'g\"h"];
    #[rustfmt::skip]
    let seqs = [
      "GTACCGCAACGTTGCAACGTCGCAACGTTGCAACGTTGCA",
      "GTACCGCAACGTTGCAACGTTATAACGTTGCAACGTTGCA",
      middle_seq,
      "ACGTTGCAACACCATAACGTTGCGGTATTGCAACGTTGCA",
      "ACGTTGCAACACCATAACGTTGCAACGCCATGGTGTTGCA",
    ]
    .map(Seq::try_from_str)
    .into_iter()
    .collect::<Result<Vec<_>, _>>()?;
    let method_args = MethodArgs::RaxmlNg(Box::new(args));
    let method = method_args.method();
    let request = TreeBuildRequest {
      names: &names,
      seqs: &seqs,
      alphabet: &Alphabet::default(),
      method: method_args,
      seed: 1,
    };
    let actual = match build_tree(request, &NoopCancel, &NoopProgress, &NoopProgress) {
      Ok(built) => Ok((
        built
          .tree
          .graph
          .get_leaves()
          .map(|leaf| built.tree.names[leaf.key()].to_owned())
          .collect::<BTreeSet<_>>(),
        built
          .tree
          .graph
          .get_internal_nodes()
          .any(|node| &built.tree.names[node.key()] == "NODE_0000000"),
      )),
      Err(error) => match error.into_report().downcast::<TreeBuildError>()? {
        TreeBuildError::Unavailable { method, .. } => Err(method),
        other @ (TreeBuildError::NonNucleotideAlphabet { .. } | TreeBuildError::TooFewSequences { .. } | TreeBuildError::EmptyNames { .. } | TreeBuildError::DuplicateNames { .. }) => return Err(Report::new(other)),
      },
    };
    let expected = if method.capability().available {
      Ok((expected_tips.into_iter().map(str::to_owned).collect(), false))
    } else {
      Err(method)
    };
    assert_eq!(expected, actual);
    Ok(())
  }

  #[rstest]
  #[case::profiled_directed(ParsimonyScoring::ProfiledDirected, false, false, 10)]
  #[case::profiled_directed_hyper_mindev(ParsimonyScoring::ProfiledDirected, true, true, 10)]
  #[case::profiled_gtr(ParsimonyScoring::ProfiledGtr, false, false, 10)]
  #[case::uniform_with_hypervariable_discovery(ParsimonyScoring::Uniform, true, false, 5)]
  #[case::profiled_zero_rounds(ParsimonyScoring::ProfiledDirected, true, true, 0)]
  fn test_profiled_parsimony_recovers_perfect_phylogeny_and_records_provenance(
    #[case] scoring: ParsimonyScoring,
    #[case] hypervariable_partition: bool,
    #[case] reroot_before_refine: bool,
    #[case] spr_rounds: usize,
  ) -> Result<(), Report> {
    let truth = helpers::perfect_phylogeny(40, 7)?;
    let len = truth.seqs[0].len();
    let partitions = vec![
      PartitionPlan {
        layout: PartitionLayout {
          number: 1,
          name: Some("even".to_owned()),
          alignment: 1,
          columns: (0..len).step_by(2).collect(),
          origin: PartitionOrigin::default(),
        },
        model: GtrModel::default(),
      },
      PartitionPlan {
        layout: PartitionLayout {
          number: 2,
          name: Some("odd".to_owned()),
          alignment: 1,
          columns: (1..len).step_by(2).collect(),
          origin: PartitionOrigin::default(),
        },
        model: GtrModel::default(),
      },
    ];
    let args = NativeParsimonyArgs {
      scoring: Some(scoring),
      hypervariable_partition: Some(hypervariable_partition),
      reroot_before_refine: Some(reroot_before_refine),
      spr_rounds: Some(spr_rounds),
      ..NativeParsimonyArgs::default()
    };
    let request = TreeBuildRequest {
      names: &truth.sample_names,
      seqs: &truth.seqs,
      alphabet: &Alphabet::default(),
      method: MethodArgs::NativeParsimony(args),
      seed: 7,
    };
    let built = build_tree_with_partitions(request, Some(&partitions), &NoopCancel, &NoopProgress, &NoopProgress)?;
    let MethodParams::NativeParsimony { parameters } = &built.provenance.parameters else {
      panic!("expected NativeParsimony provenance");
    };
    assert_eq!(parameters.scoring, scoring);
    assert_eq!(parameters.hypervariable_partition, hypervariable_partition);
    assert_eq!(parameters.reroot_before_refine, reroot_before_refine);
    assert!(
      built.partitions.is_some(),
      "finalized partition layout must be returned on BuiltTree"
    );
    assert_eq!(built.tree.graph.get_leaves().count(), truth.sample_names.len());
    if spr_rounds > 0 {
      let splits = helpers::compare_splits(&built.tree.graph, &built.tree.names, &truth.graph, &truth.names)?;
      assert_eq!(
        splits,
        helpers::SplitComparison {
          shared: 40 - 3,
          only_built: 0,
          only_truth: 0,
        }
      );
    }
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::build::params::{NativeNjParams, NativeParsimonyParams};
    use crate::build::pipeline::{NativeTree, build_native_nj, build_native_parsimony};
    use crate::build::samples::Samples;
    use crate::cancel::NoopCancel;
    use crate::progress::NoopProgress;
    use crate::test_utils::graph_clade_keys;
    use eyre::{Report, eyre};
    use itertools::{Itertools, izip};
    use maplit::btreeset;
    use ordered_float::OrderedFloat;
    use rand::RngExt;
    use std::collections::{BTreeMap, BTreeSet};
    use std::iter::repeat_n;
    use treetime_graph::clades::TipIds;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::EdgeMap;
    use treetime_graph::node::GraphNodeKey;
    use treetime_graph::node_names::NodeNames;
    use treetime_io::nwk::NwkParse;
    use treetime_primitives::{AsciiChar, Seq};
    use treetime_utils::sync::random::get_random_number_generator;

    const A: AsciiChar = AsciiChar::from_byte_unchecked(b'A');
    const C: AsciiChar = AsciiChar::from_byte_unchecked(b'C');

    #[derive(Debug)]
    pub(super) enum Method {
      Parsimony(NativeParsimonyParams),
      NeighborJoining(NativeNjParams),
    }

    impl Method {
      pub(super) fn build(&self, seqs: &[Seq], names: &[String], seed: u64) -> Result<NativeTree, Report> {
        let alphabet = Alphabet::default();
        let samples = Samples::encode(izip!(names.iter().cloned(), seqs).map(Ok), &alphabet, &NoopCancel)?;
        match self {
          Self::Parsimony(params) => build_native_parsimony(
            samples,
            &alphabet,
            params,
            seed,
            None,
            &NoopCancel,
            &NoopProgress,
            &NoopProgress,
          ),
          Self::NeighborJoining(params) => {
            build_native_nj(samples, &alphabet, params, seed, &NoopCancel, &NoopProgress, &NoopProgress)
          },
        }
      }
    }

    pub(super) struct PerfectPhylogeny {
      pub(super) graph: Graph,
      pub(super) names: NodeNames,
      pub(super) sample_names: Vec<String>,
      pub(super) seqs: Vec<Seq>,
      pub(super) variable_mutations: usize,
    }

    pub(super) fn perfect_phylogeny(n_tips: usize, seed: u64) -> Result<PerfectPhylogeny, Report> {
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

      let positions: BTreeMap<GraphNodeKey, usize> = graph
        .get_edges()
        .enumerate()
        .map(|(pos, edge)| (edge.target(), pos))
        .collect();
      let length = positions.len();
      let variable_mutations = graph.get_edges().filter(|edge| edge.source() != root).count();
      let seqs = tips
        .iter()
        .map(|&tip| {
          let mut seq: Seq = repeat_n(A, length).collect();
          let mut node = tip;
          while let Some((parent, _)) = graph.node_parent(node)? {
            seq[positions[&node]] = C;
            node = parent;
          }
          Ok(seq)
        })
        .collect::<Result<Vec<_>, Report>>()?;
      let sample_names = (0..tips.len()).map(|i| format!("t{i}")).collect_vec();
      let input_names = izip!(tips.iter().copied(), sample_names.iter().cloned().map(Some)).collect();
      let names = NodeNames::from_input(input_names, &graph)?.names;
      Ok(PerfectPhylogeny {
        graph,
        names,
        sample_names,
        seqs,
        variable_mutations,
      })
    }

    pub(super) fn tip_key(graph: &Graph, names: &NodeNames, name: &str) -> Result<GraphNodeKey, Report> {
      graph
        .get_leaves()
        .find(|leaf| &names[leaf.key()] == name)
        .map(|leaf| leaf.key())
        .ok_or_else(|| eyre!("Tip {name} not found"))
    }

    pub(super) fn path_length(
      graph: &Graph,
      branch_lengths: &EdgeMap<Option<f64>>,
      a: GraphNodeKey,
      b: GraphNodeKey,
    ) -> Result<f64, Report> {
      let ancestors = |mut node: GraphNodeKey| -> Result<BTreeMap<GraphNodeKey, f64>, Report> {
        let mut path = BTreeMap::new();
        while let Some((parent, edge)) = graph.node_parent(node)? {
          path.insert(node, branch_lengths[&edge].unwrap_or(0.0));
          node = parent;
        }
        Ok(path)
      };
      let (first, second) = (ancestors(a)?, ancestors(b)?);
      let only = |path: &BTreeMap<GraphNodeKey, f64>, other: &BTreeMap<GraphNodeKey, f64>| {
        path
          .iter()
          .filter(|(node, _)| !other.contains_key(node))
          .map(|(_, length)| length)
          .sum::<f64>()
      };
      Ok(only(&first, &second) + only(&second, &first))
    }

    pub(super) fn tip_pairs_by_distance(tree: &NwkParse) -> Result<Vec<BTreeSet<String>>, Report> {
      let tips = tree.graph.get_leaves().map(|leaf| leaf.key()).collect_vec();
      let pairs = tips
        .iter()
        .tuple_combinations()
        .map(|(&a, &b)| Ok((path_length(&tree.graph, &tree.branch_lengths, a, b)?, a, b)))
        .collect::<Result<Vec<_>, Report>>()?;
      Ok(
        pairs
          .into_iter()
          .sorted_by_key(|&(distance, ..)| OrderedFloat(distance))
          .map(|(_, a, b)| btreeset! {tree.names[a].to_owned(), tree.names[b].to_owned()})
          .collect(),
      )
    }

    #[derive(Debug, PartialEq, Eq)]
    pub(super) struct SplitComparison {
      pub(super) shared: usize,
      pub(super) only_built: usize,
      pub(super) only_truth: usize,
    }

    pub(super) fn compare_splits(
      built: &Graph,
      built_names: &NodeNames,
      truth: &Graph,
      truth_names: &NodeNames,
    ) -> Result<SplitComparison, Report> {
      let tips = |graph: &Graph, names: &NodeNames| {
        graph
          .get_leaves()
          .map(|leaf| names[leaf.key()].to_owned())
          .sorted()
          .collect_vec()
      };
      let built_tips = tips(built, built_names);
      if built_tips != tips(truth, truth_names) {
        return Err(eyre!("The two trees have different tip sets"));
      }
      let mut ids = TipIds::default();
      for name in &built_tips {
        ids.id(name);
      }
      let built_splits = splits(built, built_names, &mut ids, built_tips.len())?;
      let truth_splits = splits(truth, truth_names, &mut ids, built_tips.len())?;
      Ok(SplitComparison {
        shared: built_splits.intersection(&truth_splits).count(),
        only_built: built_splits.difference(&truth_splits).count(),
        only_truth: truth_splits.difference(&built_splits).count(),
      })
    }

    fn splits<'a>(
      graph: &Graph,
      names: &'a NodeNames,
      ids: &mut TipIds<'a>,
      n_tips: usize,
    ) -> Result<BTreeSet<Vec<usize>>, Report> {
      let mut splits = BTreeSet::new();
      for (node, tips) in graph_clade_keys(graph, names, ids)? {
        if graph.node_parent(node)?.is_none() || tips.len() < 2 || tips.len() + 1 >= n_tips {
          continue;
        }
        let split = if tips.first() == Some(&0) {
          (0..n_tips).filter(|id| tips.binary_search(id).is_err()).collect_vec()
        } else {
          tips
        };
        splits.insert(split);
      }
      Ok(splits)
    }
  }
}
