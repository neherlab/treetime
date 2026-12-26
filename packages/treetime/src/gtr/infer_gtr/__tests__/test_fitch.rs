#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::infer_gtr::common::{InferGtrOptions, infer_gtr_from_counts};
  use crate::partition::fitch::gtr_inference::get_mutation_counts_fitch;
  use crate::partition::fitch::passes::create_fitch_partition;
  use crate::pretty_assert_ulps_eq;
  use crate::progress::NoopProgress;
  use crate::test_utils::leaf_seq_inputs;
  use eyre::Report;
  use indoc::indoc;
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use std::sync::LazyLock;
  use treetime_graph::graph::Graph;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AlignmentRecord;

  static NUC_ALPHABET: LazyLock<Alphabet> = LazyLock::new(Alphabet::default);

  #[test]
  fn test_fitch_insertions_count_as_origins_without_dwell_time() -> Result<(), Report> {
    let tree = nwk_read(b"((A:0.3,(B:0.25,C:0.1)BC:0.2)ABC:0.25,D:0.4)root;".as_slice())?;
    let alignment = fasta_read(b">A\n-\n>B\n-\n>C\nA\n>D\nG\n".as_slice(), &*NUC_ALPHABET)?
      .into_iter()
      .map(AlignmentRecord::from)
      .collect();
    let inputs = leaf_seq_inputs(&tree.graph, &tree.names, alignment);
    let fitch = create_fitch_partition(&tree.graph, Alphabet::default(), inputs, &NoopCancel)?;
    let counts = get_mutation_counts_fitch(&tree.graph, &fitch, &branch_lengths_or_zero(&tree.branch_lengths))?;
    assert_eq!(counts.root_state, array![1.0, 0.0, 1.0, 0.0]);
    assert_eq!(counts.Ti, array![0.0, 0.0, 0.4, 0.0]);
    pretty_assert_ulps_eq!(counts.nij.sum(), 0.0);
    Ok(())
  }

  #[test]
  fn test_get_mutation_counts_fitch() -> Result<(), Report> {
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
      >A
      ACATCGCCNNA--GAC
      >B
      GCATCCCTGTA-NG--
      >C
      CCGGCGATGTRTTG--
      >D
      TCGGCCGTGTRTTG--
      "#}
      .as_bytes(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;

    let graph: Graph = graph;

    let alphabet = Alphabet::default();
    let fitch = create_fitch_partition(&graph, alphabet, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;

    let counts_actual = get_mutation_counts_fitch(&graph, &fitch, &branch_lengths_or_zero(&branch_lengths))?;
    assert_eq!(
      counts_actual.nij,
      array![[0., 0., 0., 0.], [2., 0., 0., 1.], [3., 2., 0., 0.], [0., 1., 1., 0.]]
    );
    // The final AC starts at A. Each base contributes one origin and
    // neither accumulates the 0.1 units of time on the edge into A.
    assert_eq!(counts_actual.root_state, array![5.0, 4.0, 3.0, 4.0]);
    pretty_assert_ulps_eq!(array![1.88, 2.845, 2.515, 2.54], counts_actual.Ti, epsilon = 1e-9);

    Ok(())
  }

  #[test]
  fn test_infer_gtr_fitch() -> Result<(), Report> {
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {r#"
      >A
      ACATCGCCNNA--GAC
      >B
      GCATCCCTGTA-NG--
      >C
      CCGGCGATGTRTTG--
      >D
      TCGGCCGTGTRTTG--
      "#}
      .as_bytes(),
      &*NUC_ALPHABET,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root:0.01;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;

    let graph: Graph = graph;

    let alphabet = Alphabet::default();
    let fitch = create_fitch_partition(&graph, alphabet, leaf_seq_inputs(&graph, &names, aln), &NoopCancel)?;

    let counts = get_mutation_counts_fitch(&graph, &fitch, &branch_lengths_or_zero(&branch_lengths))?;
    let actual = infer_gtr_from_counts(
      &counts,
      &InferGtrOptions {
        pc: 0.1,
        ..InferGtrOptions::default()
      },
      &NoopProgress,
    )?;

    pretty_assert_ulps_eq!(
      array![
        [0.0, 1.9074427583289317, 2.7747391139030033, 0.1793348776651245],
        [1.9074427583289317, 0.0, 1.3413479544718554, 1.3901746699043647],
        [2.7747391139030033, 1.3413479544718554, 0.0, 0.7635149989520688],
        [0.1793348776651245, 1.3901746699043647, 0.7635149989520688, 0.0]
      ],
      &actual.W,
      epsilon = 1e-7
    );

    pretty_assert_ulps_eq!(
      array![
        0.17489749465990773,
        0.2623474702741756,
        0.29298593835188347,
        0.26976909671403315
      ],
      &actual.pi,
      epsilon = 1e-7
    );
    pretty_assert_ulps_eq!(1.010806997737656, actual.mu.value(), epsilon = 1e-7);

    Ok(())
  }
}
