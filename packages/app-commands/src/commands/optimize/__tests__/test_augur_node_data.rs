#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::project_root;
  use pretty_assertions::assert_eq;
  use serde_json::json;
  use std::path::PathBuf;
  use treetime::optimize::partition_rates::PartitionRates;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::io::json::{json_read_str, json_value_read_str, to_json_value};
  use treetime_utils::pretty_assert_relative_eq;
  use util_augur_node_data_json::AugurNodeDataJsonRefine;

  #[test]
  fn test_augur_node_data_optimize_branch_lengths() {
    let data = helpers::write_and_read("(leaf_a:0.005,leaf_b:0.010)root;");

    pretty_assert_relative_eq!(data.nodes["leaf_a"].branch_length, 0.005, max_relative = 1e-10);
    pretty_assert_relative_eq!(data.nodes["leaf_b"].branch_length, 0.010, max_relative = 1e-10);
    pretty_assert_relative_eq!(data.nodes["root"].branch_length, 0.0);
  }

  #[test]
  fn test_augur_node_data_optimize_only_branch_length_field() {
    let data = helpers::write_and_read("(leaf_a:0.005,leaf_b:0.010)root;");

    for (name, node) in &data.nodes {
      assert!(node.numdate.is_none(), "{name}: numdate must be omitted");
      assert!(node.clock_length.is_none(), "{name}: clock_length must be omitted");
      assert!(
        node.mutation_length.is_none(),
        "{name}: mutation_length must be omitted"
      );
      assert!(node.raw_date.is_none(), "{name}: raw_date must be omitted");
      assert!(node.date.is_none(), "{name}: date must be omitted");
      assert!(node.date_inferred.is_none(), "{name}: date_inferred must be omitted");
      assert!(
        node.num_date_confidence.is_none(),
        "{name}: num_date_confidence must be omitted"
      );
    }
  }

  #[test]
  fn test_augur_node_data_optimize_metadata() {
    let data = helpers::write_and_read("(leaf_a:0.005,leaf_b:0.010)root;");

    assert!(data.metadata.clock.is_none());
    assert_eq!(Some("aln.fasta"), data.metadata.alignment.as_deref());
    assert_eq!(Some("tree.nwk"), data.metadata.input_tree.as_deref());
  }

  #[test]
  fn test_augur_node_data_optimize_metadata_joins_every_alignment_path() {
    let parse = nwk_read(&b"(leaf_a:0.005,leaf_b:0.010)root;"[..]).unwrap();
    let alignments = [PathBuf::from("ha/aln.fasta"), PathBuf::from("na/aln.fasta")];

    let data = helpers::build(
      &parse.graph,
      &parse.names,
      &parse.branch_lengths,
      None,
      &alignments,
      None,
    );

    assert_eq!(Some("ha/aln.fasta,na/aln.fasta"), data.metadata.alignment.as_deref());
  }

  #[test]
  fn test_augur_node_data_optimize_generated_by() {
    let data = helpers::write_and_read("(leaf_a:0.005,leaf_b:0.010)root;");
    let generated_by = data.generated_by.unwrap();
    assert_eq!(
      ("treetime", env!("CARGO_PKG_VERSION")),
      (generated_by.program.as_str(), generated_by.version.as_str())
    );
  }

  #[test]
  fn test_augur_node_data_optimize_roundtrip() {
    let json_str = helpers::write_json("(leaf_a:0.005,leaf_b:0.010)root;");

    let original = json_value_read_str(&json_str).unwrap();
    let typed: AugurNodeDataJsonRefine = json_read_str(&json_str).unwrap();
    let roundtripped = to_json_value(&typed).unwrap();

    assert_eq!(original, roundtripped);
  }

  #[test]
  fn test_augur_node_data_optimize_drops_input_support_label() {
    let json_str = helpers::write_json("((leaf_a:0.005,leaf_b:0.010)0.999:0.003,leaf_c:0.02)root;");
    let data = json_value_read_str(&json_str).unwrap();

    assert_eq!(json!({ "branch_length": 0.003 }), data["nodes"]["NODE_0000000"]);
  }

  #[test]
  fn test_augur_node_data_optimize_mutations_mode_branch_length_is_count() {
    let data = helpers::write_and_read_with_mutations("(leaf_a:0.005,leaf_b:0.010)root;", &[(0, 3), (1, 7)]);

    pretty_assert_relative_eq!(data.nodes["leaf_a"].branch_length, 3.0);
    pretty_assert_relative_eq!(data.nodes["leaf_b"].branch_length, 7.0);
    pretty_assert_relative_eq!(data.nodes["root"].branch_length, 0.0);
  }

  #[test]
  fn test_augur_node_data_optimize_mutations_mode_no_mutation_length() {
    let data = helpers::write_and_read_with_mutations("(leaf_a:0.005,leaf_b:0.010)root;", &[(0, 3), (1, 7)]);

    for node in data.nodes.values() {
      assert!(node.mutation_length.is_none());
    }
  }

  #[test]
  fn test_augur_node_data_optimize_end_to_end() {
    use treetime::alphabet::alphabet::Alphabet;
    use treetime::cancel::NoopCancel;
    use treetime::gtr::get_gtr::GtrModel;
    use treetime::optimize::indel::IndelPolicy;
    use treetime::optimize::params::OptimizeLoopSettings;
    use treetime::optimize::params::{BranchOptMethod, InitialGuessMode, TopologyOps};
    use treetime::optimize::pipeline::{self, OptimizeInput, OptimizeParams};
    use treetime::partition::split::SequenceInput;
    use treetime::progress::NoopProgress;
    use treetime::seq::alignment::{SequenceSource, pair_leaf_sequences};
    use treetime_io::fasta::fasta_read_file;
    use treetime_io::nwk::nwk_read_file;

    let root = project_root();
    let alphabet = Alphabet::default();
    let nwk_parsed = nwk_read_file(root.join("data/flu/h3n2/20/tree.nwk")).unwrap();
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let sequences: Vec<AlignmentRecord> = fasta_read_file(root.join("data/flu/h3n2/20/aln.fasta.xz"), &alphabet)
      .unwrap()
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();

    let params = OptimizeParams {
      dense: None,
      initial_guess: InitialGuessMode::default(),
      reroot_spec: None,
      loop_settings: OptimizeLoopSettings {
        max_iter: 2,
        dp: 0.1,
        damping: 0.75,
        opt_method: BranchOptMethod::default(),
        indel_policy: IndelPolicy::Include,
        topology_ops: TopologyOps::default(),
        partition_rates: PartitionRates::Estimate,
        spr: None,
      },
    };
    let sequences = pair_leaf_sequences(&graph, &names, sequences).sequences;
    let length = sequences.common_length().unwrap();
    let mask = sequences.mask(length, &alphabet);
    let input = OptimizeInput {
      graph,
      names,
      sequences: SequenceInput::whole_alignments(
        vec![SequenceSource {
          path: root.join("data/flu/h3n2/20/aln.fasta.xz"),
          alphabet,
          length,
          nodes: sequences.nodes,
          mask,
          samples: None,
        }],
        &GtrModel::default(),
      )
      .unwrap(),
      branch_lengths,
      scopes: None,
    };

    let output = pipeline::run(&params, input, &NoopCancel, &NoopProgress, &NoopProgress).unwrap();

    let data = helpers::build_augur_node_data_json_from_output(
      &output,
      &[PathBuf::from("aln.fasta")],
      Some(std::path::Path::new("tree.nwk")),
    );

    assert!(!data.nodes.is_empty(), "node data must contain nodes");
    for (name, node) in &data.nodes {
      assert!(
        node.branch_length.is_finite() && node.branch_length >= 0.0,
        "{name}: branch_length must be finite and non-negative, got {}",
        node.branch_length
      );
    }
  }

  mod helpers {
    use app_output::annotated_graph::{AnnotatedGraph, AnnotatedTreeView, Divergence};
    use app_output::augur_node_data_refine::{RefineRun, build_augur_node_data_refine};
    use treetime_graph::key_map::EdgeMap;

    use std::path::{Path, PathBuf};
    use treetime::optimize::pipeline::OptimizeOutput;

    use treetime_graph::graph::Graph;
    use treetime_graph::node_names::NodeNames;

    use treetime_io::nwk::nwk_read;
    use treetime_utils::io::json::{JsonPretty, json_read_str, json_write_str};
    use util_augur_node_data_json::AugurNodeDataJsonRefine;

    pub(super) fn write_json(nwk: &str) -> String {
      let parse = nwk_read(nwk.as_bytes()).unwrap();
      let data = build(
        &parse.graph,
        &parse.names,
        &parse.branch_lengths,
        None,
        &[PathBuf::from("aln.fasta")],
        Some(Path::new("tree.nwk")),
      );
      json_write_str(&data, JsonPretty(true)).unwrap()
    }

    pub(super) fn write_and_read(nwk: &str) -> AugurNodeDataJsonRefine {
      json_read_str(write_json(nwk)).unwrap()
    }

    pub(super) fn write_and_read_with_mutations(nwk: &str, edge_counts: &[(usize, usize)]) -> AugurNodeDataJsonRefine {
      let parse = nwk_read(nwk.as_bytes()).unwrap();
      let edges = parse.graph.get_edges().collect::<Vec<_>>();
      let counts: EdgeMap<usize> = edge_counts
        .iter()
        .map(|&(idx, count)| (edges[idx].key(), count))
        .collect();
      let data = build(
        &parse.graph,
        &parse.names,
        &parse.branch_lengths,
        Some(&counts),
        &[PathBuf::from("aln.fasta")],
        Some(Path::new("tree.nwk")),
      );
      json_read_str(json_write_str(&data, JsonPretty(true)).unwrap()).unwrap()
    }

    pub(super) fn build_augur_node_data_json_from_output(
      output: &OptimizeOutput,
      alignments: &[PathBuf],
      input_tree: Option<&Path>,
    ) -> AugurNodeDataJsonRefine {
      let data = build(
        &output.graph,
        &output.names,
        &output.branch_lengths,
        None,
        alignments,
        input_tree,
      );
      json_read_str(json_write_str(&data, JsonPretty(true)).unwrap()).unwrap()
    }

    pub(super) fn build(
      graph: &Graph,
      names: &NodeNames,
      branch_lengths: &EdgeMap<Option<f64>>,
      mutation_counts: Option<&EdgeMap<usize>>,
      alignments: &[PathBuf],
      input_tree: Option<&Path>,
    ) -> AugurNodeDataJsonRefine {
      let annotated = AnnotatedGraph {
        graph,
        names,
        divergence_branch_lengths: branch_lengths,
        time_branch_lengths: None,
        divergence: Divergence::CumulativeBranchLength,
        sequences: None,
        dates: None,
        traits: None,
      };
      let run = RefineRun {
        alignments,
        mutation_counts,
        input_tree,
        clock_model: None,
        tree_build: None,
      };
      build_augur_node_data_refine(&AnnotatedTreeView::new(&annotated).unwrap(), &run).unwrap()
    }
  }
}
