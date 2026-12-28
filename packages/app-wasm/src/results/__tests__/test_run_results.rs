#[cfg(test)]
mod tests {
  use crate::results::auspice::display_auspice;
  use crate::results::clock::{ClockLine, RootToTip};
  use crate::results::models::RunModel;
  use crate::results::run_results::{CommandResults, RunResults, read_run, run_results};
  use crate::web_command::WebCommand;
  use app_output::output_plan::OutputSelection;
  use eyre::Report;
  use helpers::{clock_model, finished_run, output_path, timetree_config, zika};
  use itertools::izip;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use std::fs;
  use tempfile::tempdir;
  use treetime_utils::io::json::to_json_value;
  use treetime_utils::vec_of_owned;

  #[test]
  fn test_run_results_of_a_timetree_run_hold_estimates_and_regression() -> Result<(), Report> {
    let finished = finished_run(WebCommand::Timetree, &timetree_config(None));

    let results = run_results(&finished.run)?;

    let model = clock_model(&finished)?;
    let RunResults {
      tree,
      results: CommandResults::Timetree(timetree),
      problems,
      ..
    } = results
    else {
      panic!("a timetree run has timetree results");
    };
    let estimates = timetree.estimates.expect("the run wrote an Auspice tree");
    let RootToTip { points, line } = timetree.root_to_tip.expect("app runs write the clock regression table");
    assert_eq!(
      (
        Vec::<String>::new(),
        20,
        20,
        20,
        Some(ClockLine {
          rate: model.clock_rate(),
          intercept: model.intercept()
        }),
        Some(model.clock_rate()),
      ),
      (
        problems.into_iter().map(|problem| problem.message).collect(),
        tree.expect("the run wrote an Auspice tree").tips().count(),
        estimates.samples,
        points.iter().filter(|point| point.date.is_some()).count(),
        line,
        estimates.clock_rate,
      )
    );
    assert_eq!(timetree.iterations.len(), estimates.iterations);
    assert!(estimates.log_likelihood.is_some());
    Ok(())
  }

  #[test]
  fn test_run_results_of_a_clock_run_count_dated_samples_and_outliers() -> Result<(), Report> {
    let finished = finished_run(
      WebCommand::Clock,
      &json!({ "tree": zika("tree.nwk"), "metadata": zika("metadata.tsv") }),
    );

    let CommandResults::Clock(clock) = run_results(&finished.run)?.results else {
      panic!("a clock run has clock results");
    };

    let points = clock
      .root_to_tip
      .expect("the clock command writes its regression table")
      .points;
    assert_eq!(
      (20, points.iter().filter(|point| point.outlier).count(), 20),
      (clock.estimates.dated_samples, clock.estimates.outliers, points.len())
    );
    Ok(())
  }

  #[test]
  fn test_run_results_of_an_ancestral_run_sum_the_mutations_of_the_branches() -> Result<(), Report> {
    let finished = finished_run(
      WebCommand::Ancestral,
      &json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")] }),
    );

    let results = run_results(&finished.run)?;
    let CommandResults::Ancestral(ancestral) = &results.results else {
      panic!("an ancestral run has ancestral results");
    };

    let on_tree: usize = results
      .tree
      .as_ref()
      .map_or(0, |tree| tree.nodes.iter().map(|node| node.mutations.len()).sum());
    assert_eq!(
      (on_tree, true, true),
      (
        ancestral.mutations,
        ancestral.mutations > 0,
        ancestral.recurrent_sites.iter().all(|site| site.branches > 1)
      )
    );
    Ok(())
  }

  #[test]
  fn test_run_results_of_an_optimize_run_list_one_substitution_model_per_partition_and_the_indel_rate_per_alignment()
  -> Result<(), Report> {
    let finished = finished_run(
      WebCommand::Optimize,
      &json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")] }),
    );
    let model = |mu: f64| {
      json!({
        "model_type": "inferred",
        "model_name": "infer",
        "mu": mu,
        "pi": [0.5, 0.5],
        "W": [[0.0, 2.0], [2.0, 0.0]],
        "n_states": 2,
      })
    };
    let entry = |partition: usize, name: &str, alignment: usize, site_range: &str, mu: f64| {
      let mut entry = json!({
        "kind": "sequence",
        "partition": partition,
        "name": name,
        "alignment": alignment,
        "sites": 50,
        "site_ranges": [site_range],
        "states": ["A", "T"],
      });
      entry
        .as_object_mut()
        .expect("entry is an object")
        .extend(model(mu).as_object().expect("model is an object").clone());
      entry
    };
    fs::write(
      output_path(&finished, OutputSelection::Model),
      json!({
        "alignments": [
          { "alignment": 1, "path": "ha/aligned.fasta", "sites": 100, "indel_rate": 0.5 },
          { "alignment": 2, "path": "na/aligned.fasta", "sites": 50 },
        ],
        "models": [
          entry(1, "cp12", 1, "1-50", 0.75),
          entry(2, "cp3", 1, "51-100", 1.25),
          entry(3, "na", 2, "1-50", 1.0),
        ],
      })
      .to_string(),
    )?;

    let results = run_results(&finished.run)?;

    let summary = |partition: usize, name: &str, alignment: usize, path: &str, mu: f64| {
      json!({
        "kind": "sequence",
        "partition": partition,
        "name": name,
        "alignment": alignment,
        "path": path,
        "sites": 50,
        "model": "infer",
        "mu": mu,
        "states": ["A", "T"],
        "pi": [0.5, 0.5],
        "rates": [[0.0, mu], [mu, 0.0]],
        "shared_params": [],
      })
    };
    assert_eq!(
      json!({
        "alignments": [
          { "alignment": 1, "path": "ha/aligned.fasta", "sites": 100, "indel_rate": 0.5 },
          { "alignment": 2, "path": "na/aligned.fasta", "sites": 50 },
        ],
        "models": [
          summary(1, "cp12", 1, "ha/aligned.fasta", 0.75),
          summary(2, "cp3", 1, "ha/aligned.fasta", 1.25),
          summary(3, "na", 2, "na/aligned.fasta", 1.0),
        ],
        "shared_params": [],
      }),
      to_json_value(&results.models)?
    );
    Ok(())
  }

  #[rstest]
  #[case::ancestral_marginal(WebCommand::Ancestral, json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")], "method_anc": "marginal" }))]
  fn test_run_results_list_the_sequence_model_the_run_fitted(
    #[case] command: WebCommand,
    #[case] config: Value,
  ) -> Result<(), Report> {
    let finished = finished_run(command, &config);

    let models = run_results(&finished.run)?.models.models;

    let [RunModel::Sequence(model)] = models.as_slice() else {
      panic!("the run lists one sequence model, got {models:?}");
    };
    assert_eq!(
      (
        1,
        1,
        Some(zika("aln.fasta.xz")),
        vec_of_owned!["A", "C", "G", "T"],
        true
      ),
      (
        model.partition,
        model.alignment,
        model.path.clone(),
        model.states.clone(),
        model.mu > 0.0
      )
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::timetree( WebCommand::Timetree,  timetree_config(None))]
  #[case::ancestral(WebCommand::Ancestral, json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")] }))]
  #[case::clock(    WebCommand::Clock,     json!({ "tree": zika("tree.nwk"), "metadata": zika("metadata.tsv") }))]
  #[trace]
  fn test_run_auspice_changes_only_color_scales_and_leaves_the_written_file_unchanged(
    #[case] command: WebCommand,
    #[case] config: Value,
  ) -> Result<(), Report> {
    let finished = finished_run(command, &config);
    let path = output_path(&finished, OutputSelection::Auspice);
    let written = fs::read(&path)?;

    let auspice = read_run(&finished.run)?.auspice.expect("the run wrote an Auspice file");
    let document = to_json_value(&display_auspice(auspice)?)?;

    let mut expected: Value = serde_json::from_slice(&written)?;
    let displayed = document["meta"]["colorings"].as_array().expect("colorings");
    for (coloring, shown) in izip!(expected["meta"]["colorings"].as_array_mut().expect("colorings"), displayed) {
      if let Some(scale) = shown.get("scale") {
        coloring["scale"] = scale.clone();
      }
    }
    assert_eq!((written, expected), (fs::read(&path)?, document));
    Ok(())
  }

  mod helpers {
    use crate::command::{RUN_OUTPUT_DIR, config_from_settings, prepare_text, run_command};
    use crate::results::outputs::{FinishedRun, RunFiles, run_files};
    use crate::web_command::WebCommand;
    use app_commands::json_value::SparseConfig;
    use app_output::output_plan::OutputSelection;
    use eyre::Report;
    use serde_json::{Value, json};
    use std::path::{Path, PathBuf};
    use tempfile::{TempDir, tempdir};
    use treetime::cancel::NoopCancel;
    use treetime::clock::clock_model::ClockModel;
    use treetime::progress::NoopProgress;
    use treetime_utils::io::json::json_read_file;

    pub(super) struct TestRun {
      pub run: FinishedRun,
      pub dir: TempDir,
    }

    pub(super) fn timetree_config(clock_rate: Option<f64>) -> Value {
      let mut config = json!({
        "tree": zika("tree.nwk"),
        "metadata": zika("metadata.tsv"),
        "alignment": [zika("aln.fasta.xz")],
        "max_iter": 2,
        "seed": 7,
      });
      if let Some(clock_rate) = clock_rate {
        config["clock_rate"] = json!(clock_rate);
      }
      config
    }

    pub(super) fn finished_run(command: WebCommand, config: &Value) -> TestRun {
      let prepared = prepare_text(command, "config.json", &config.to_string()).unwrap();
      let dir = tempdir().unwrap();
      let mut in_dir = prepared.config.clone();
      in_dir.insert("output_all".to_owned(), json!(dir.path().join(RUN_OUTPUT_DIR)));
      let args = config_from_settings(command, &Value::Object(in_dir))
        .and_then(|config| config.args())
        .unwrap();
      run_command(&args, dir.path(), &NoopCancel, &NoopProgress, &NoopProgress).unwrap();
      TestRun {
        run: FinishedRun {
          command,
          config: SparseConfig(prepared.config),
          folder: dir.path().to_path_buf(),
        },
        dir,
      }
    }

    pub(super) fn clock_model(finished: &TestRun) -> Result<ClockModel, Report> {
      json_read_file(output_path(finished, OutputSelection::ClockModel))
    }

    pub(super) fn output_path(finished: &TestRun, kind: OutputSelection) -> PathBuf {
      let RunFiles { output_files, .. } = run_files(&finished.run).unwrap();
      let file = output_files
        .iter()
        .find(|file| file.kind == kind)
        .expect("the run wrote the output file");
      finished.dir.path().join(&file.path)
    }

    pub(super) fn zika(file: &str) -> PathBuf {
      dataset("zika/20", file)
    }

    pub(super) fn dataset(name: &str, file: &str) -> PathBuf {
      Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../data")
        .join(name)
        .join(file)
    }
  }
}
