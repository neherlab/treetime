#[cfg(test)]
mod tests {
  use crate::command::AppCommandExt;
  use app_commands::command::AppCommand;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use std::path::Path;
  use treetime_utils::assert_error;

  #[test]
  fn test_prepare_run_drops_client_output_paths() {
    let config = json!({
      "tree": "t.nwk",
      "metadata": "m.tsv",
      "output_all": "/etc",
      "output_tree_nwk": "/etc/passwd",
      "output_clock_model": "../x.json",
      "newick_annotations": "beast",
    });
    let prepared = AppCommand::Clock
      .prepare_run(&config, Path::new("/runs/r/out"))
      .unwrap();
    assert_eq!(
      (Some(json!("/runs/r/out")), None, None, Some(json!("beast"))),
      (
        prepared.config.get("output_all").cloned(),
        prepared.config.get("output_tree_nwk").cloned(),
        prepared.config.get("output_clock_model").cloned(),
        prepared.config.get("newick_annotations").cloned()
      )
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::output_overwrites_input(
    json!({ "tree": "/runs/r/out/prune.nwk" }),
    "--tree '/runs/r/out/prune.nwk' names the same file as the output --output-all '/runs/r/out/prune.nwk': the run \
     would overwrite its own input"
  )]
  #[case::standard_input_twice(
    json!({ "tree": "-", "remove_file": "/dev/stdin" }),
    "Standard input can be read only once, but --tree and --remove-file read it"
  )]
  #[trace]
  fn test_prepare_run_rejects_paths_that_the_run_cannot_read_safely(#[case] config: Value, #[case] expected: &str) {
    assert_error!(AppCommand::Prune.prepare_run(&config, Path::new("/runs/r/out")), expected);
  }
}
