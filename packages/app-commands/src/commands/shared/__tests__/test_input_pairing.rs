#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::RecordingLog;
  use crate::commands::shared::alignment::{PairedAlignment, pair_alignment};
  use crate::commands::shared::dates_input::read_input_dates;
  use crate::commands::shared::topology_order_args::target_positions;
  use crate::commands::shared::tree_input::read_input_tree;
  use helpers::{dates_input, leaf_keys, warning};
  use treetime_graph::keymap;

  use pretty_assertions::assert_eq;
  use std::fs;
  use std::path::Path;
  use tempfile::tempdir;
  use treetime::progress::{RunWarning, RunWarningKind};
  use treetime_io::dates_csv::DateConstraint;
  use treetime_io::nwk::{TREE_DIALECT_DEFAULT, nwk_read};
  use treetime_primitives::Seq;
  use treetime_utils::{assert_error, o, vec_of_owned};

  const TREE: &str = "((A:0.1,A:0.1)X:0.1,B:0.1)root;";

  #[test]
  fn test_input_pairing_tree_with_a_repeated_name_raises_one_warning() {
    let dir = tempdir().unwrap();
    let path = dir.path().join("tree.nwk");
    fs::write(&path, format!("{TREE}\n")).unwrap();
    let log = RecordingLog::default();

    read_input_tree(&path, TREE_DIALECT_DEFAULT, &log).unwrap();

    assert_eq!(
      vec![warning(
        RunWarningKind::DuplicateNodeNames,
        &format!(
          "The tree '{}' gives the same name to more than one node: A. TreeTime keeps the name of the first such node and writes the others as <name>_2, <name>_3 and so on. Nodes with the same input name still receive the same data from the other inputs.",
          path.display()
        ),
      )],
      log.into_warnings()
    );
  }

  #[test]
  fn test_input_pairing_alignment_keeps_the_first_record_of_a_name_for_every_leaf_with_that_name() {
    let tree = nwk_read(TREE.as_bytes()).unwrap();
    let names = tree.names.clone();
    let records = vec![
      helpers::record("A", Some("first"), "ACGT"),
      helpers::record("B", None, "GGGG"),
      helpers::record("A", Some("second"), "TTTT"),
      helpers::record("Z", None, "CCCC"),
    ];
    let log = RecordingLog::default();

    let PairedAlignment { sequences, descs } =
      pair_alignment(records, Path::new("aln.fasta"), &tree.graph, &names, &log);

    let [a1, a2] = leaf_keys(&tree, "A")[..] else {
      panic!("the tree has two leaves named A")
    };
    let b = leaf_keys(&tree, "B")[0];
    let leaf_seqs = [a1, a2, b].map(|key| sequences.nodes[&key].seq.as_ref().map(ToString::to_string));
    assert_eq!(
      (
        [Some(o!("ACGT")), Some(o!("ACGT")), Some(o!("GGGG"))],
        keymap! { a1 => Some(o!("first")), a2 => Some(o!("first")), b => None },
        vec![(o!("Z"), Seq::try_from_str("CCCC").unwrap())],
        vec![warning(
          RunWarningKind::DuplicateSequenceNames,
          "The alignment 'aln.fasta' has more than one sequence named A. TreeTime uses the first sequence of each name.",
        )],
      ),
      (leaf_seqs, descs, sequences.unmatched, log.into_warnings())
    );
  }

  #[test]
  fn test_input_pairing_dates_keep_the_first_row_of_a_name_for_every_node_with_that_name() {
    let dir = tempdir().unwrap();
    let path = dir.path().join("metadata.tsv");
    fs::write(&path, "strain\tdate\nA\t2001\nB\t2002\nA\t2005\n").unwrap();
    let tree = nwk_read(TREE.as_bytes()).unwrap();
    let names = tree.names.clone();
    let log = RecordingLog::default();

    let actual = read_input_dates(&dates_input(&path, false), &tree.graph, &names, &log).unwrap();

    let [a1, a2] = leaf_keys(&tree, "A")[..] else {
      panic!("the tree has two leaves named A")
    };
    let b = leaf_keys(&tree, "B")[0];
    let date = |value: &str| DateConstraint {
      raw: value.to_owned(),
      ..DateConstraint::exact(value.parse().unwrap())
    };
    assert_eq!(
      (
        keymap! { a1 => date("2001"), a2 => date("2001"), b => date("2002") },
        vec![warning(
          RunWarningKind::DuplicateMetadataNames,
          &format!(
            "The metadata '{}' has more than one row named A. TreeTime uses the first row of each name.",
            path.display()
          ),
        )],
      ),
      (actual, log.into_warnings())
    );
  }

  #[test]
  fn test_input_pairing_dates_stop_on_an_invalid_date() {
    let dir = tempdir().unwrap();
    let path = dir.path().join("metadata.tsv");
    fs::write(&path, "strain\tdate\nA\t2001\nB\t2021-02-29\n").unwrap();
    let tree = nwk_read(TREE.as_bytes()).unwrap();

    let actual = read_input_dates(
      &dates_input(&path, false),
      &tree.graph,
      &tree.names,
      &RecordingLog::default(),
    );

    assert_error!(
      actual,
      format!(
        "The metadata '{}' has invalid dates:\n  B: '2021-02-29' (day 29 does not exist in 2021-02)\nCorrect these cells, or pass --allow-invalid-dates to give these samples no date.",
        path.display()
      )
    );
  }

  #[test]
  fn test_input_pairing_dates_allowed_invalid_date_gives_no_date_and_a_warning() {
    let dir = tempdir().unwrap();
    let path = dir.path().join("metadata.tsv");
    fs::write(&path, "strain\tdate\nA\t2001\nB\t2021-02-29\n").unwrap();
    let tree = nwk_read(TREE.as_bytes()).unwrap();
    let log = RecordingLog::default();

    let actual = read_input_dates(&dates_input(&path, true), &tree.graph, &tree.names, &log).unwrap();

    let [a1, a2] = leaf_keys(&tree, "A")[..] else {
      panic!("the tree has two leaves named A")
    };
    let date_a = DateConstraint {
      raw: o!("2001"),
      ..DateConstraint::exact(2001.0)
    };
    assert_eq!(
      (
        keymap! { a1 => date_a.clone(), a2 => date_a },
        vec![RunWarning {
          kind: RunWarningKind::InvalidDates,
          message: format!(
            "The metadata '{}' has invalid dates, and these samples get no date: B: '2021-02-29' (day 29 does not exist in 2021-02)",
            path.display()
          ),
          names: vec![o!("B")],
        }],
      ),
      (actual, log.into_warnings())
    );
  }

  #[test]
  fn test_input_pairing_target_order_gives_leaves_that_share_a_name_its_first_position() {
    let tree = nwk_read(TREE.as_bytes()).unwrap();

    let actual = target_positions(vec_of_owned!["B", "A", "Z", "A"], &tree.graph, &tree.names);

    let [a1, a2] = leaf_keys(&tree, "A")[..] else {
      panic!("the tree has two leaves named A")
    };
    assert_eq!(keymap! { leaf_keys(&tree, "B")[0] => 0, a1 => 1, a2 => 1 }, actual);
  }

  mod helpers {
    use crate::commands::shared::dates_input::DatesInput;
    use crate::commands::shared::metadata::{DateColumnArgs, MetadataIdArgs, MetadataInput};
    use itertools::Itertools;
    use std::path::Path;
    use treetime::progress::{RunWarning, RunWarningKind};
    use treetime_graph::node::GraphNodeKey;
    use treetime_io::fasta::FastaRecord;
    use treetime_io::nwk::NwkParse;
    use treetime_primitives::Seq;
    use treetime_utils::o;

    pub(super) fn leaf_keys(tree: &NwkParse, name: &str) -> Vec<GraphNodeKey> {
      let names = tree.names.clone();
      tree
        .graph
        .get_leaves()
        .map(|leaf| leaf.key())
        .filter(|key| names.pairing_name(*key) == name)
        .sorted()
        .collect()
    }

    pub(super) fn record(name: &str, desc: Option<&str>, seq: &str) -> FastaRecord {
      FastaRecord {
        seq_name: name.to_owned(),
        desc: desc.map(str::to_owned),
        seq: Seq::try_from_str(seq).unwrap(),
      }
    }

    pub(super) fn dates_input(path: &Path, allow_invalid_dates: bool) -> DatesInput {
      let metadata_id = MetadataIdArgs::default();
      DatesInput {
        metadata: MetadataInput {
          path: path.to_path_buf(),
          id_columns: metadata_id.metadata_id_columns,
          delimiters: metadata_id.metadata_delimiters,
        },
        date_column: None,
        date_format: DateColumnArgs::default().date_format,
        allow_invalid_dates,
      }
    }

    pub(super) fn warning(kind: RunWarningKind, message: &str) -> RunWarning {
      RunWarning {
        kind,
        message: message.to_owned(),
        names: vec![o!("A")],
      }
    }
  }
}
