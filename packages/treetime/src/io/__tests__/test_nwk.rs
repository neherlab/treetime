#[cfg(test)]
mod tests {
  use eyre::Report;
  use maplit::btreemap;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use std::path::PathBuf;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkNodeComments, NwkWriteOptions, nwk_read, nwk_read_file, nwk_write_str};

  #[rustfmt::skip]
  #[rstest]
  #[case::binary_tree(          "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root;", (7, 6, 4))]
  #[case::no_branch_lengths(    "((A,B)AB,(C,D)CD)root;",                            (7, 6, 4))]
  #[case::single_node(          "A;",                                                (1, 0, 1))]
  #[case::polytomy(             "(A:0.1,B:0.2,C:0.3)root;",                          (4, 3, 3))]
  #[case::nested_polytomy(      "((A:0.1,B:0.2,C:0.3)ABC:0.4,D:0.5,E:0.6)root;",     (7, 6, 5))]
  #[case::zero_length_branches( "((A:0,B:0.2)AB:0,(C:0.2,D:0)CD:0.05)root;",         (7, 6, 4))]
  #[case::negative_length(      "(A:-0.001,B:0.2)root;",                             (3, 2, 2))]
  #[trace]
  fn test_nwk_roundtrip(#[case] input: &str, #[case] expected_counts: (usize, usize, usize)) -> Result<(), Report> {
    let nwk_parsed = nwk_read(input.as_bytes())?;
    let graph = nwk_parsed.graph;

    let counts = (graph.get_nodes().count(), graph.get_edges().count(), graph.get_leaves().count());
    let output = nwk_write_str(
      &GraphSchedule::new(&graph)?.into_tree()?,
      &nwk_parsed.names,
      &nwk_parsed.branch_lengths,
      &NwkWriteOptions::default(),
      &NwkNodeComments::new(),
    )?;
    assert_eq!((expected_counts, input), (counts, output.as_str()));
    Ok(())
  }

  #[test]
  fn test_nwk_reads_hybrid_marker_as_part_of_name() -> Result<(), Report> {
    let parse = nwk_read(b"((A,(B)x#H1)c,(x#H1,C)d);".as_slice())?;

    assert_eq!(vec!["x#H1".to_owned()], parse.duplicate_names);
    Ok(())
  }

  #[test]
  fn test_nwk_parse_error_includes_position() {
    let result = nwk_read(b"(A:0.1,B:0.2".as_slice());
    let err = result.unwrap_err();
    let msg = format!("{err:?}");
    assert!(
      msg.contains("line") || msg.contains("-->"),
      "Parse error should include position info, got: {msg}"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::plain(        "((A:0.123,B:0.456)AB:0.789,C:1.5)root;", btreemap! { "A" => Some(0.123), "B" => Some(0.456), "AB" => Some(0.789), "C" => Some(1.5) })]
  #[case::beast_comment("(A[&prob=0.95]:0.1,B:0.2);",              btreemap! { "A" => Some(0.1), "B" => Some(0.2) })]
  #[trace]
  fn test_nwk_parse_reads_branch_lengths(
    #[case] input: &str,
    #[case] expected: BTreeMap<&str, Option<f64>>,
  ) -> Result<(), Report> {
    let nwk_parsed = nwk_read(input.as_bytes())?;

    let actual: BTreeMap<&str, Option<f64>> = nwk_parsed
      .graph
      .get_edges()
      .map(|edge| (&nwk_parsed.names[edge.target()], nwk_parsed.branch_lengths[&edge.key()]))
      .collect();
    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_nwk_parse_all_datasets() -> Result<(), Report> {
    let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data");
    let trees = helpers::find_files_recursive(&data_dir, "tree.nwk")?;
    assert!(!trees.is_empty(), "data/ directory should contain tree.nwk files");

    for path in &trees {
      let nwk_parsed = nwk_read_file(path)?;
      let graph = nwk_parsed.graph;
      assert!(graph.get_nodes().next().is_some(), "Tree {path:?} should have nodes");
      assert!(graph.get_edges().next().is_some(), "Tree {path:?} should have edges");
    }

    Ok(())
  }

  mod helpers {
    use eyre::{Report, WrapErr};
    use std::path::{Path, PathBuf};

    pub(super) fn find_files_recursive(dir: &Path, filename: &str) -> Result<Vec<PathBuf>, Report> {
      let mut results = Vec::new();
      for entry in std::fs::read_dir(dir).wrap_err("When listing the fixture directory")? {
        let path = entry.wrap_err("When reading a fixture directory entry")?.path();
        if path.is_dir() {
          results.extend(find_files_recursive(&path, filename)?);
        } else if path.file_name().is_some_and(|n| n == filename) {
          results.push(path);
        }
      }
      Ok(results)
    }
  }
}
