#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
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
  use ndarray::{Array1, Array2, array};
  use pretty_assertions::assert_eq;
  use std::sync::LazyLock;
  use treetime_graph::graph::Graph;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{AlignmentRecord, AsciiChar};

  static NUC_ALPHABET: LazyLock<Alphabet> = LazyLock::new(Alphabet::default);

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
    assert_eq!(counts_actual.root_state, array![4.0, 3.0, 3.0, 4.0]);
    pretty_assert_ulps_eq!(
      array![1.98, 2.9450000000000003, 2.515, 2.540000000000001],
      counts_actual.Ti,
      epsilon = 1e-9
    );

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

    #[rustfmt::skip]
    pretty_assert_ulps_eq!(
      array![
        [0.0,                 2.1567017680232325, 2.93298871836496,   0.18775845828035076],
        [2.1567017680232325,  0.0,                1.3929195016896851, 1.4272381931784248 ],
        [2.93298871836496,    1.3929195016896851, 0.0,                0.7542786200460015 ],
        [0.18775845828035076, 1.4272381931784248, 0.7542786200460015, 0.0                ]
      ],
      &actual.W,
      epsilon = 1e-7
    );

    pretty_assert_ulps_eq!(
      array![
        0.14891142173559996,
        0.24137243159539404,
        0.312938802474481,
        0.2967773441945249
      ],
      &actual.pi,
      epsilon = 1e-7
    );
    pretty_assert_ulps_eq!(0.953916352368934, actual.mu.value(), epsilon = 1e-7);

    Ok(())
  }

  #[test]
  fn test_get_mutation_counts_fitch_aa_aligns_counts_with_model_indices() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Aa)?;
    let aln: Vec<AlignmentRecord> = fasta_read(
      indoc! {br#"
      >L1
      A*Y
      >L2
      C*Y
      "#}
      .as_slice(),
      &alphabet,
    )?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();

    let nwk_parsed = nwk_read(b"(L1:0.2,L2:0.4)root;".as_slice())?;
    let graph = nwk_parsed.graph;
    let names = nwk_parsed.names;
    let branch_lengths = nwk_parsed.branch_lengths;

    let fitch = create_fitch_partition(
      &graph,
      alphabet.clone(),
      leaf_seq_inputs(&graph, &names, aln),
      &NoopCancel,
    )?;
    let counts = get_mutation_counts_fitch(&graph, &fitch, &branch_lengths_or_zero(&branch_lengths))?;

    let idx = |c: u8| alphabet.index(AsciiChar::from_byte_unchecked(c)).unwrap();
    let n = alphabet.n_canonical();

    let mut expected_root_state = Array1::<f64>::zeros(n);
    expected_root_state[idx(b'A')] = 1.0;
    expected_root_state[idx(b'Y')] = 1.0;
    expected_root_state[idx(b'*')] = 1.0;

    let mut expected_nij = Array2::<f64>::zeros((n, n));
    expected_nij[[idx(b'C'), idx(b'A')]] = 1.0;

    let mut expected_ti = Array1::<f64>::zeros(n);
    expected_ti[idx(b'A')] = 0.4;
    expected_ti[idx(b'C')] = 0.2;
    expected_ti[idx(b'Y')] = 0.6;
    expected_ti[idx(b'*')] = 0.6;

    assert_eq!(expected_root_state, counts.root_state);
    assert_eq!(expected_nij, counts.nij);
    pretty_assert_ulps_eq!(expected_ti, counts.Ti, max_ulps = 4);

    Ok(())
  }
}
