#[cfg(test)]
mod tests {
  use app_commands::data_index::{DataIndex, IndexedFile};
  use helpers::{config_text, index_of};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::{assert_error, o, vec_of_owned};

  #[test]
  fn test_data_index_build_index_leaves_out_hidden_files_and_hidden_folders() {
    let index = index_of(&["usher/.gitignore", "usher/.cache/tree.nwk", "usher/README.md"], &[]).unwrap();
    assert_eq!(
      DataIndex {
        files: vec![IndexedFile {
          path: o!("usher/README.md"),
          size: 15,
        }],
        datasets: vec![],
        configs: vec![],
        pipelines: vec![],
      },
      index
    );
  }

  #[test]
  fn test_data_index_build_index_rejects_a_config_input_without_a_tracked_file() {
    let content = config_text("clock", "tree: \"tree.nwk\"\nmetadata: \"metadata.tsv\"\n");
    assert_error!(
      index_of(&["a/tree.nwk", "a/clock.yaml"], &[("a/clock.yaml", &content)]),
      "When indexing the input files of example configuration 'a/clock.yaml': When reading the input setting `metadata`: the path 'a/metadata.tsv' names no tracked file of the data folder"
    );
  }

  #[test]
  fn test_data_index_build_index_rejects_a_config_input_outside_the_data_folder() {
    let content = config_text("clock", "tree: \"../../tree.nwk\"\n");
    assert_error!(
      index_of(&["a/tree.nwk", "a/clock.yaml"], &[("a/clock.yaml", &content)]),
      "When indexing the input files of example configuration 'a/clock.yaml': When reading the input setting `tree`: the path 'a/../../tree.nwk' leaves the data folder"
    );
  }

  #[test]
  fn test_data_index_build_index_rejects_an_absolute_config_input() {
    let content = config_text("clock", "tree: \"/data/a/tree.nwk\"\n");
    assert_error!(
      index_of(&["a/tree.nwk", "a/clock.yaml"], &[("a/clock.yaml", &content)]),
      "When indexing the input files of example configuration 'a/clock.yaml': When reading the input setting `tree`: the path '/data/a/tree.nwk' is outside the data folder"
    );
  }

  #[test]
  fn test_data_index_build_index_reads_only_the_listed_files() {
    let config = config_text("clock", "tree: \"tree.nwk\"\n");
    let index = index_of(
      &["a/tree.nwk", "a/clock.yaml"],
      &[("a/clock.yaml", &config), ("usher/clock.yaml", &config)],
    )
    .unwrap();
    assert_eq!(
      (
        vec_of_owned!["a/clock.yaml", "a/tree.nwk"],
        vec_of_owned!["a"],
        vec_of_owned!["a/clock.yaml"]
      ),
      (
        index.files.into_iter().map(|file| file.path).collect::<Vec<_>>(),
        index
          .datasets
          .into_iter()
          .map(|dataset| dataset.name)
          .collect::<Vec<_>>(),
        index.configs.into_iter().map(|config| config.path).collect::<Vec<_>>()
      )
    );
  }

  #[rstest]
  #[case::parent("../secret.txt")]
  #[case::absolute("/etc/passwd")]
  #[case::not_normalized("a/./tree.nwk")]
  #[case::empty("")]
  #[trace]
  fn test_data_index_build_index_rejects_a_file_list_path_outside_the_data_folder(#[case] path: &str) {
    assert_error!(
      index_of(&["a/tree.nwk", path], &[]),
      format!("the file list names '{path}', which is not a normalized path relative to the data folder")
    );
  }

  mod helpers {
    use crate::data_index::build_data_index;
    use app_commands::config::directive::schema_directive;
    use app_commands::data_index::DataIndex;
    use eyre::Report;
    use treetime_utils::{make_error, make_internal_report};

    pub(super) fn index_of(paths: &[&str], contents: &[(&str, &str)]) -> Result<DataIndex, Report> {
      build_data_index(
        paths.iter().map(|path| (*path).to_owned()).collect(),
        |path| Ok(u64::try_from(path.len()).unwrap()),
        |path| {
          contents
            .iter()
            .find(|(name, _)| *name == path)
            .map(|(_, content)| (*content).to_owned())
            .ok_or_else(|| make_internal_report!("the test has no content for '{path}'"))
        },
        |_| make_error!("the test reads no pipeline"),
      )
    }

    pub(super) fn config_text(command: &str, settings: &str) -> String {
      let directive = schema_directive(command);
      format!("{directive}\n# Example of {command}.\n{settings}")
    }
  }
}
