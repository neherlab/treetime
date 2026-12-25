#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::sparse;
  use crate::json_float::JsonFloat;
  use crate::results::auspice::run_auspice;
  use crate::results::clock::{ClockLine, RootToTip};
  use crate::results::models::RunModel;
  use crate::results::run_results::{CommandResults, RunResults, run_results};
  use crate::runs::headline::RunHeadline;
  use crate::runs::manager::RunManager;
  use crate::runs::record::CreateRunRequest;
  use app_commands::command::AppCommand;
  use app_output::output_plan::OutputSelection;
  use eyre::Report;
  use helpers::{auspice_path, clock_model, finished_run, output_path, timetree_config, zika};
  use itertools::izip;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use std::fs;
  use tempfile::tempdir;
  use treetime_utils::io::json::to_json_value;
  use treetime_utils::{assert_error, vec_of_owned};

  #[test]
  fn test_run_results_of_a_timetree_run_hold_estimates_and_regression() -> Result<(), Report> {
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let id = finished_run(&runs, AppCommand::Timetree, timetree_config(None));

    let results = run_results(&runs, &id)?;

    let model = clock_model(&runs, &id)?;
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
  fn test_run_results_headline_repeats_the_estimates_of_the_results() -> Result<(), Report> {
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let id = finished_run(&runs, AppCommand::Timetree, timetree_config(None));

    let CommandResults::Timetree(timetree) = run_results(&runs, &id)?.results else {
      panic!("a timetree run has timetree results");
    };
    let estimates = timetree.estimates.expect("the run wrote an Auspice tree");
    assert_eq!(
      RunHeadline {
        root_date: estimates.root_date,
        clock_rate: estimates.clock_rate.map(JsonFloat),
        r_squared: estimates.r_squared.map(JsonFloat),
        recurrent_substitutions: None,
      },
      runs.get(&id)?.headline
    );
    Ok(())
  }

  #[test]
  fn test_run_results_of_a_clock_run_count_dated_samples_and_outliers() -> Result<(), Report> {
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let id = finished_run(
      &runs,
      AppCommand::Clock,
      json!({ "tree": zika("tree.nwk"), "metadata": zika("metadata.tsv") }),
    );

    let CommandResults::Clock(clock) = run_results(&runs, &id)?.results else {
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
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let id = finished_run(
      &runs,
      AppCommand::Ancestral,
      json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")] }),
    );

    let results = run_results(&runs, &id)?;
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
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let id = finished_run(
      &runs,
      AppCommand::Optimize,
      json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")] }),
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
      output_path(&runs, &id, OutputSelection::Model),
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

    let results = run_results(&runs, &id)?;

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
  #[case::ancestral_marginal(AppCommand::Ancestral, json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")], "method_anc": "marginal" }))]
  fn test_run_results_list_the_sequence_model_the_run_fitted(
    #[case] command: AppCommand,
    #[case] config: Value,
  ) -> Result<(), Report> {
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let id = finished_run(&runs, command, config);

    let models = run_results(&runs, &id)?.models.models;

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

  #[test]
  fn test_run_results_refuse_a_run_that_did_not_finish() -> Result<(), Report> {
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let created = runs.create(&CreateRunRequest {
      command: AppCommand::Clock,
      config: sparse(json!({ "tree": zika("tree.nwk") })),
      defer_start: true,
    })?;

    assert_error!(
      run_results(&runs, &created.id),
      format!("run `{}` has no results: it is created", created.id.as_str())
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::timetree( AppCommand::Timetree,  timetree_config(None))]
  #[case::ancestral(AppCommand::Ancestral, json!({ "tree": zika("tree.nwk"), "alignment": [zika("aln.fasta.xz")] }))]
  #[case::clock(    AppCommand::Clock,     json!({ "tree": zika("tree.nwk"), "metadata": zika("metadata.tsv") }))]
  #[trace]
  fn test_run_auspice_changes_only_color_scales_and_leaves_the_written_file_unchanged(
    #[case] command: AppCommand,
    #[case] config: Value,
  ) -> Result<(), Report> {
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let id = finished_run(&runs, command, config);
    let path = auspice_path(&runs, &id);
    let written = fs::read(&path)?;

    let document = to_json_value(&run_auspice(&runs, &id)?)?;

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

  #[test]
  fn test_run_auspice_refuses_a_run_that_did_not_finish() -> Result<(), Report> {
    let root = tempdir()?;
    let runs = RunManager::open(root.path())?;
    let created = runs.create(&CreateRunRequest {
      command: AppCommand::Clock,
      config: sparse(json!({ "tree": zika("tree.nwk") })),
      defer_start: true,
    })?;

    assert_error!(
      run_auspice(&runs, &created.id),
      format!("run `{}` has no results: it is created", created.id.as_str())
    );
    Ok(())
  }

  mod helpers {
    use crate::__tests__::test_support::tests::sparse;
    use crate::job::JobId;
    use crate::runs::manager::RunManager;
    use crate::runs::record::{CreateRunRequest, RunStatus, StartRunRequest};
    use app_commands::command::AppCommand;
    use app_output::output_plan::OutputSelection;
    use eyre::Report;
    use serde_json::{Value, json};
    use std::path::{Path, PathBuf};
    use std::sync::Arc;
    use treetime::clock::clock_model::ClockModel;
    use treetime_utils::io::json::json_read_file;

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

    pub(super) fn clock_model(runs: &Arc<RunManager>, id: &JobId) -> Result<ClockModel, Report> {
      let record = runs.get(id)?;
      let file = record
        .output_files
        .iter()
        .find(|file| file.kind == OutputSelection::ClockModel)
        .expect("the run wrote a clock model");
      json_read_file(runs.store().out_dir(id).join(&file.path))
    }

    pub(super) fn finished_run(runs: &Arc<RunManager>, command: AppCommand, config: Value) -> JobId {
      let created = runs
        .create(&CreateRunRequest {
          command,
          config: sparse(config),
          defer_start: true,
        })
        .unwrap();
      runs
        .start(
          &created.id,
          &StartRunRequest::default(),
          Box::new(|_config: &mut Value| Ok(())),
        )
        .unwrap()
        .run();
      assert_eq!(RunStatus::Ok, runs.get(&created.id).unwrap().status);
      created.id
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

    pub(super) fn auspice_path(runs: &Arc<RunManager>, id: &JobId) -> PathBuf {
      output_path(runs, id, OutputSelection::Auspice)
    }

    pub(super) fn output_path(runs: &Arc<RunManager>, id: &JobId, kind: OutputSelection) -> PathBuf {
      let record = runs.get(id).unwrap();
      let file = record
        .output_files
        .iter()
        .find(|file| file.kind == kind)
        .expect("the run wrote the output file");
      runs.store().out_dir(id).join(&file.path)
    }
  }
}
