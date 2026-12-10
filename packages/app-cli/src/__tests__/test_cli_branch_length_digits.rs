#[cfg(test)]
mod tests {
  use eyre::Report;
  use helpers::{DigitsSource, cli_error, config_error, run_ancestral};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use tempfile::tempdir;
  use treetime_utils::assert_error;

  #[rustfmt::skip]
  #[rstest]
  #[case::zero(    "0")]
  #[case::eighteen("18")]
  #[trace]
  fn test_cli_branch_length_digits_outside_the_range_is_error(#[case] value: &str) {
    let expected = format!(
      "error: invalid value '{value}' for '--branch-length-digits <DIGITS>': '{value}' is not a number of significant digits from 1 to 17: 17 digits keep every branch length exact\n\nFor more information, try '--help'.\n"
    );
    assert_eq!(expected, cli_error(value));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::zero(    "0",  "invalid configuration: branch_length_digits: 0 is less than the minimum of 1"    )]
  #[case::eighteen("18", "invalid configuration: branch_length_digits: 18 is greater than the maximum of 17")]
  #[trace]
  fn test_cli_branch_length_digits_outside_the_range_in_a_config_file_is_error(
    #[case] value: &str,
    #[case] expected: &str,
  ) {
    assert_error!(config_error(value), expected);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::flag(       DigitsSource::Flag)]
  #[case::config_file(DigitsSource::ConfigFile)]
  #[trace]
  fn test_cli_branch_length_digits_reach_the_tree_outputs_of_ancestral(
    #[case] source: DigitsSource,
  ) -> Result<(), Report> {
    let dir = tempdir()?;

    let (nwk, nexus) = run_ancestral(dir.path(), source)?;

    let expected_nwk = "(A:0.00123457,B:0.2)root;\n";
    let expected_nexus_tree = r#"  Tree tree1 = (A:0.00123457,B[&mutations="T8A"]:0.2)root;"#;
    assert_eq!(
      (expected_nwk, Some(expected_nexus_tree)),
      (nwk.as_str(), nexus.lines().find(|line| line.starts_with("  Tree ")))
    );
    Ok(())
  }

  mod helpers {
    use crate::__tests__::test_cli_support::tests::helpers::treetime_command;
    use crate::cli::treetime_cli::{resolve_args, treetime_parse_cli_args};
    use crate::run::run_command;
    use clap::ColorChoice;
    use eyre::{Report, eyre};
    use std::fs;
    use std::path::Path;
    use tempfile::tempdir;
    use treetime::progress::NoopProgress;

    #[derive(Clone, Copy, Debug)]
    pub(super) enum DigitsSource {
      Flag,
      ConfigFile,
    }

    pub(super) fn run_ancestral(dir: &Path, source: DigitsSource) -> Result<(String, String), Report> {
      let tree = dir.join("tree.nwk");
      let alignment = dir.join("aln.fasta");
      let nwk = dir.join("out.nwk");
      let nexus = dir.join("out.nexus");
      fs::write(&tree, "(A:0.00123456789,B:0.2)root;\n")?;
      fs::write(&alignment, ">A\nACGTACGT\n>B\nACGTACGA\n")?;
      let mut argv = vec![
        "treetime".to_owned(),
        "ancestral".to_owned(),
        "--tree".to_owned(),
        path_text(&tree),
        "--alignment".to_owned(),
        path_text(&alignment),
        "--output-tree-nwk".to_owned(),
        path_text(&nwk),
        "--output-tree-nexus".to_owned(),
        path_text(&nexus),
      ];
      match source {
        DigitsSource::Flag => argv.extend(["--branch-length-digits".to_owned(), "6".to_owned()]),
        DigitsSource::ConfigFile => {
          let config = dir.join("config.yaml");
          fs::write(&config, "branch_length_digits: 6\n")?;
          argv.extend(["--config".to_owned(), path_text(&config)]);
        },
      }
      let parsed = treetime_parse_cli_args(argv, ColorChoice::Never)
        .map_err(|error| eyre!("the command line did not parse: {error:?}"))?;
      run_command(resolve_args(parsed)?.command, &NoopProgress, &NoopProgress)?;
      Ok((fs::read_to_string(&nwk)?, fs::read_to_string(&nexus)?))
    }

    fn path_text(path: &Path) -> String {
      path.to_string_lossy().into_owned()
    }

    pub(super) fn cli_error(value: &str) -> String {
      let argv = [
        "treetime",
        "ancestral",
        "--tree",
        "tree.nwk",
        "--branch-length-digits",
        value,
        "-O",
        "out",
      ];
      match treetime_command().try_get_matches_from(argv) {
        Ok(_) => panic!("the CLI accepted --branch-length-digits {value}"),
        Err(error) => error.render().to_string(),
      }
    }

    pub(super) fn config_error(value: &str) -> Result<(), Report> {
      let dir = tempdir()?;
      let path = dir.path().join("config.yaml");
      fs::write(&path, format!("tree: tree.nwk\nbranch_length_digits: {value}\n"))?;
      let argv = [
        "treetime".to_owned(),
        "ancestral".to_owned(),
        "--config".to_owned(),
        path.to_string_lossy().into_owned(),
        "-O".to_owned(),
        dir.path().join("out").to_string_lossy().into_owned(),
      ];
      let parsed = treetime_parse_cli_args(argv, ColorChoice::Never)
        .map_err(|error| eyre!("the command line did not parse: {error:?}"))?;
      resolve_args(parsed).map(|_| ())
    }
  }
}
