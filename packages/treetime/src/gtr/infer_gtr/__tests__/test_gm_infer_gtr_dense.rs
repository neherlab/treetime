#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::gtr::GTR;
  use crate::gtr::infer_gtr::common::{InferGtrOptions, InferGtrResult, infer_gtr_from_counts};
  use crate::partition::marginal::dense::partition::PartitionMarginalDense;
  use crate::partition::marginal::reconstruction::DenseReconstruction;
  use crate::partition::marginal::shared::update::TransitionCounts;
  use crate::pretty_assert_ulps_eq;
  use crate::progress::NoopProgress;
  use crate::test_utils::leaf_seq_inputs;
  use deser::Deserialize;
  use eyre::Report;
  use ndarray::{Array1, Array2};
  use rstest::rstest;
  use std::collections::BTreeMap;
  use std::fs;
  use std::path::{Path, PathBuf};
  use std::sync::LazyLock;
  use treetime_graph::key_map::EdgeMap;

  use treetime_graph::graph::Graph;
  use treetime_io::fasta::{fasta_read, fasta_read_file};
  use treetime_io::nwk::{nwk_read, nwk_read_file};
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::adapters::{Array2Rows, ArrayVec};
  use treetime_utils::io::json::json_read_str;

  #[rstest]
  #[case::simple_4taxa("simple_4taxa")]
  #[case::star_topology("star_topology")]
  #[case::caterpillar("caterpillar")]
  #[case::multiple_mutations("multiple_mutations")]
  #[case::varying_branch_lengths("varying_branch_lengths")]
  #[case::large_branchy_uneven("large_branchy_uneven")]
  fn test_gm_infer_gtr_dense_synthetic(#[case] case_name: &str) -> Result<(), Report> {
    let case = &INPUTS.synthetic[case_name];
    let expected = &OUTPUTS.synthetic[case_name];

    let fasta_str = alignment_to_fasta(&case.alignment);
    let aln: Vec<AlignmentRecord> = fasta_read(fasta_str.as_bytes(), &*NUC_ALPHABET)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();
    let (graph, recon, branch_lengths) = setup_dense_partition(&case.tree, &aln)?;

    let counts = recon.partition.count_transitions(
      &recon.gtr,
      &graph,
      &branch_lengths_or_zero(&branch_lengths),
      &recon.node_states,
      &recon.edges.backward,
      &recon.edges.forward,
    )?;
    let actual = gtr_from_inference(&infer_gtr_from_counts(
      &counts,
      &InferGtrOptions::default(),
      &NoopProgress,
    )?)?;

    pretty_assert_ulps_eq!(&expected.w, &actual.W(), epsilon = 1e-8);
    pretty_assert_ulps_eq!(&expected.pi, &actual.pi(), epsilon = 1e-8);
    pretty_assert_ulps_eq!(expected.mu, actual.mu(), epsilon = 1e-8);

    Ok(())
  }

  #[rstest]
  #[case::dengue_20("dengue_20")]
  #[case::ebola_20("ebola_20")]
  #[case::flu_h3n2_20("flu_h3n2_20")]
  #[case::rsv_a_20("rsv_a_20")]
  #[case::lassa_L_50("lassa_L_50")]
  #[case::tb_20("tb_20")]
  // TODO: slow dataset, disabled to keep the test run short
  // #[case::mpox_clade_ii_20("mpox_clade_ii_20")] // Slow
  fn test_gm_infer_gtr_dense_real_with_gaps_as_unknowns(#[case] case_name: &str) -> Result<(), Report> {
    let case = &INPUTS.real[case_name];
    let expected = &OUTPUTS.real[case_name];

    let (graph, recon, branch_lengths) = setup_dense_partition_from_files(&case.tree_path, &case.alignment_path)?;
    let counts = recon.partition.count_transitions(
      &recon.gtr,
      &graph,
      &branch_lengths_or_zero(&branch_lengths),
      &recon.node_states,
      &recon.edges.backward,
      &recon.edges.forward,
    )?;
    let actual = gtr_from_inference(&infer_gtr_from_counts(
      &counts,
      &InferGtrOptions::default(),
      &NoopProgress,
    )?)?;

    pretty_assert_ulps_eq!(&expected.w, &actual.W(), epsilon = 1e-6);
    pretty_assert_ulps_eq!(&expected.pi, &actual.pi(), epsilon = 1e-6);
    pretty_assert_ulps_eq!(expected.mu, actual.mu(), epsilon = 1e-6);

    Ok(())
  }

  const FIXTURES_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/src/gtr/infer_gtr/__tests__/__fixtures__");

  #[derive(Debug, Deserialize)]
  struct Inputs {
    synthetic: BTreeMap<String, SyntheticCase>,
    real: BTreeMap<String, RealCase>,
  }

  #[derive(Debug, Deserialize)]
  struct SyntheticCase {
    tree: String,
    alignment: BTreeMap<String, String>,
  }

  #[derive(Debug, Deserialize)]
  struct RealCase {
    tree_path: String,
    alignment_path: String,
  }

  #[derive(Debug, Deserialize)]
  struct Outputs {
    synthetic: BTreeMap<String, ExpectedGtr>,
    real: BTreeMap<String, ExpectedGtr>,
  }

  #[derive(Debug, Deserialize)]
  struct ExpectedGtr {
    #[deser(rename = "W", as = Array2Rows)]
    w: Array2<f64>,
    #[deser(as = ArrayVec)]
    pi: Array1<f64>,
    mu: f64,
  }

  static INPUTS: LazyLock<Inputs> = LazyLock::new(|| {
    let path = Path::new(FIXTURES_DIR).join("gm_infer_gtr_dense_inputs.json");
    let content = fs::read_to_string(&path).expect("Failed to read inputs JSON");
    json_read_str(&content).expect("Failed to parse inputs JSON")
  });
  static OUTPUTS: LazyLock<Outputs> = LazyLock::new(|| {
    let path = Path::new(FIXTURES_DIR).join("gm_infer_gtr_dense_outputs.json");
    let content = fs::read_to_string(&path).expect("Failed to read outputs JSON");
    json_read_str(&content).expect("Failed to parse outputs JSON")
  });
  static NUC_ALPHABET: LazyLock<Alphabet> = LazyLock::new(|| Alphabet::new(AlphabetName::Nuc).unwrap());
  static PROJECT_ROOT: LazyLock<PathBuf> = LazyLock::new(|| {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
      .parent()
      .and_then(|p| p.parent())
      .expect("Failed to find project root")
      .to_path_buf()
  });

  fn setup_dense_partition(
    tree_nwk: &str,
    aln: &[AlignmentRecord],
  ) -> Result<(Graph, DenseReconstruction, EdgeMap<Option<f64>>), Report> {
    let nwk_parsed = nwk_read(tree_nwk.as_bytes())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let graph: Graph = graph;
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gtr = jc69(JC69Params {
      alphabet: AlphabetName::Nuc,
      ..JC69Params::default()
    })?;

    let partition = PartitionMarginalDense::new(alphabet, &graph, &leaf_seq_inputs(&graph, &names, aln.to_vec()))?;
    let recon = DenseReconstruction::seeded(partition, gtr);
    let (recon, _) = recon.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    Ok((graph, recon, branch_lengths))
  }

  fn setup_dense_partition_from_files(
    tree_path: impl AsRef<Path>,
    alignment_path: impl AsRef<Path>,
  ) -> Result<(Graph, DenseReconstruction, EdgeMap<Option<f64>>), Report> {
    let tree_path = PROJECT_ROOT.join(tree_path);
    let alignment_path = PROJECT_ROOT.join(alignment_path);

    let nwk_parsed = nwk_read_file(&tree_path)?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;

    let graph: Graph = graph;
    let mut aln: Vec<AlignmentRecord> = fasta_read_file(alignment_path, &*NUC_ALPHABET)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();

    // The v0 fixtures used the no-gap alphabet. Preserve that observation
    // model explicitly. Independent insertion origins have analytic tests
    // in partition/marginal/__tests__/test_insertion_origins.rs.
    for record in &mut aln {
      for state in record.seq.as_mut_slice() {
        if NUC_ALPHABET.is_gap(*state) {
          *state = NUC_ALPHABET.unknown();
        }
      }
    }
    let gtr = jc69(JC69Params {
      alphabet: AlphabetName::Nuc,
      ..JC69Params::default()
    })?;

    let partition = PartitionMarginalDense::new(NUC_ALPHABET.clone(), &graph, &leaf_seq_inputs(&graph, &names, aln))?;
    let recon = DenseReconstruction::seeded(partition, gtr);
    let (recon, _) = recon.marginal_update(&graph, &branch_lengths_or_zero(&branch_lengths), &NoopCancel)?;
    Ok((graph, recon, branch_lengths))
  }

  fn gtr_from_inference(result: &InferGtrResult) -> Result<GTR, Report> {
    GTR::builder()
      .n_states(result.pi.len())
      .mu(result.mu)
      .W(result.W.clone())
      .pi(result.pi.clone())
      .build()
  }

  fn alignment_to_fasta(aln: &BTreeMap<String, String>) -> String {
    aln
      .iter()
      .map(|(name, seq)| format!(">{name}\n{seq}"))
      .collect::<Vec<_>>()
      .join("\n")
  }
}
