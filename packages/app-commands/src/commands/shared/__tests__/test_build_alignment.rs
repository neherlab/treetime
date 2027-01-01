#[cfg(test)]
mod tests {
  use crate::commands::shared::build_alignment::{BuildAlignment, join_build_alignment};
  use helpers::records;
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use std::path::PathBuf;
  use treetime_primitives::Seq;
  use treetime_utils::assert_error;

  #[test]
  fn test_build_alignment_joins_the_files_by_sample_name() {
    let paths = vec![PathBuf::from("a.fasta"), PathBuf::from("b.fasta")];
    let files = vec![
      records(&[("A", "ACGT"), ("B", "ACGA")]),
      records(&[("B", "TT"), ("A", "GG")]),
    ];
    let expected = BuildAlignment {
      names: vec!["A".to_owned(), "B".to_owned()],
      seqs: vec![
        Seq::try_from_str("ACGTGG").unwrap(),
        Seq::try_from_str("ACGATT").unwrap(),
      ],
      lengths: vec![4, 2],
    };
    assert_eq!(expected, join_build_alignment(&paths, &files).unwrap());
  }

  #[test]
  fn test_build_alignment_rejects_a_file_whose_sequences_differ_in_length() {
    let paths = vec![PathBuf::from("a.fasta"), PathBuf::from("b.fasta")];
    let files = vec![
      records(&[("A", "ACGT"), ("B", "AC"), ("C", "ACGT")]),
      records(&[("A", "GG"), ("B", "GGTT"), ("C", "GG")]),
    ];
    assert_error!(
      join_build_alignment(&paths, &files),
      indoc! {r#"
        In alignment 'a.fasta': When calculating length of sequences: Sequences are expected to all have the same length, but found the following lengths:

        Length 2:
            "B"

        Length 4:
            "A"
            "C""#}
    );
  }

  mod helpers {
    use treetime_io::fasta::FastaRecord;
    use treetime_primitives::Seq;

    pub(super) fn records(entries: &[(&str, &str)]) -> Vec<FastaRecord> {
      entries
        .iter()
        .map(|(name, seq)| FastaRecord {
          seq_name: (*name).to_owned(),
          desc: None,
          seq: Seq::try_from_str(seq).unwrap(),
        })
        .collect()
    }
  }
}
