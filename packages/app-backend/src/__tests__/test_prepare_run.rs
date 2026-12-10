#[cfg(test)]
mod tests {
  use crate::command::AppCommandExt;
  use app_commands::command::AppCommand;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use std::path::Path;
  use treetime_utils::assert_error;

  #[rustfmt::skip]
  #[rstest]
  #[case::timetree_defaults( AppCommand::Timetree,  json!(null),             json!(["nwk", "nexus", "auspice", "divergence-nwk", "divergence-nexus", "node-data", "model", "sequences", "clock-model", "dates", "tracelog", "rtt"]))]
  #[case::clock_defaults(    AppCommand::Clock,     json!(null),             json!(["nwk", "nexus", "clock-model", "rtt", "rtt-chart", "auspice"]))]
  #[case::ancestral_defaults(AppCommand::Ancestral, json!(null),             json!(["nwk", "nexus", "node-data", "model", "sequences", "auspice"]))]
  #[case::homoplasy_defaults(AppCommand::Homoplasy, json!(null),             json!(["nwk", "nexus", "homoplasy-stats", "homoplasy-report", "auspice"]))]
  #[case::homoplasy_chosen(  AppCommand::Homoplasy, json!(["nwk"]),          json!(["nwk", "auspice", "homoplasy-stats"]))]
  #[case::mugration_defaults(AppCommand::Mugration, json!(null),             json!(["nwk", "nexus", "node-data", "model", "traits", "auspice"]))]
  #[case::optimize_defaults( AppCommand::Optimize,  json!(null),             json!(["nwk", "nexus", "node-data", "model", "auspice"]))]
  #[case::prune_defaults(    AppCommand::Prune,     json!(null),             json!(["nwk", "nexus", "auspice"]))]
  #[case::prune_chosen(      AppCommand::Prune,     json!(["mat-pb"]),        json!(["mat-pb", "auspice"]))]
  #[case::timetree_chosen(   AppCommand::Timetree,  json!(["nwk"]),          json!(["nwk", "auspice", "tracelog", "rtt", "model"]))]
  #[case::timetree_has_one(  AppCommand::Timetree,  json!(["tracelog"]),     json!(["tracelog", "auspice", "rtt", "model"]))]
  #[case::clock_all(         AppCommand::Clock,     json!(["all"]),          json!(["all"]))]
  #[case::build_defaults(    AppCommand::Build,     json!(null),             json!(["nwk", "nexus", "auspice"]))]
  #[trace]
  fn test_prepare_run_adds_the_outputs_the_views_need(
    #[case] command: AppCommand,
    #[case] chosen: Value,
    #[case] expected: Value,
  ) {
    let mut config = match command {
      AppCommand::Timetree => json!({ "tree": "t.nwk", "metadata": "m.tsv", "alignment": ["a.fasta"] }),
      AppCommand::Clock => json!({ "tree": "t.nwk", "metadata": "m.tsv" }),
      AppCommand::Mugration => json!({ "tree": "t.nwk", "metadata": "m.tsv", "attribute": "country" }),
      AppCommand::Ancestral | AppCommand::Homoplasy | AppCommand::Optimize | AppCommand::Prune => {
        json!({ "tree": "t.nwk", "alignment": ["a.fasta"] })
      },
      AppCommand::Build => json!({ "alignment": ["a.fasta"], "tree_builder": "native-parsimony" }),
    };
    if !chosen.is_null() {
      config["output_selection"] = chosen;
    }
    let prepared = command.prepare_run(&config, Path::new("/runs/r/out")).unwrap();
    assert_eq!(
      (expected, json!("/runs/r/out")),
      (prepared.config["output_selection"].clone(), prepared.config["output_all"].clone())
    );
  }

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

  #[test]
  fn test_prepare_run_lists_settings_changed_from_the_defaults() {
    let config = json!({
      "tree": "t.nwk",
      "metadata": "m.tsv",
      "clock_filter": 2.0,
      "keep_root": true,
      "allow_negative_rate": true,
    });
    let prepared = AppCommand::Clock
      .prepare_run(&config, Path::new("/runs/r/out"))
      .unwrap();
    let mut changed = prepared.changed_settings;
    changed.sort();
    assert_eq!(vec!["allow_negative_rate", "clock_filter", "keep_root"], changed);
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
