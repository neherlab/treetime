#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::command_args;
  use crate::command::run_command;
  use crate::events::{IterationEvent, JobEvent, JobProgress};
  use crate::web_command::WebCommand;
  use helpers::timetree_config;
  use parking_lot::Mutex;
  use pretty_assertions::assert_eq;
  use serde_json::json;
  use tempfile::tempdir;
  use treetime::cancel::NoopCancel;
  use treetime_utils::io::json::from_json_value;
  use treetime_utils::io::json::to_json_value;

  #[test]
  fn test_iteration_events_carry_the_estimated_clock_rate_and_r_squared() {
    let outdir = tempdir().unwrap();
    let args = command_args(WebCommand::Timetree, &timetree_config(outdir.path())).unwrap();
    let events: Mutex<Vec<IterationEvent>> = Mutex::new(vec![]);
    let progress = JobProgress::new(|event| {
      if let JobEvent::Iteration { data: iteration } = event {
        events.lock().push(iteration);
      }
    });
    run_command(&args, outdir.path(), &NoopCancel, &progress, &progress).unwrap();
    let events = events.into_inner();
    assert!(!events.is_empty());
    assert!(
      events.iter().all(|event| event.clock_rate.0 > 0.0
        && event
          .r_squared
          .is_some_and(|r_squared| (0.0..=1.0).contains(&r_squared.0))),
      "every iteration of an estimated clock has a positive rate and an R² in [0, 1]: {events:?}"
    );
  }

  #[test]
  fn test_iteration_events_of_a_fixed_rate_have_that_rate_and_no_r_squared() {
    let outdir = tempdir().unwrap();
    let mut config = timetree_config(outdir.path());
    config["clock_rate"] = json!(0.0008);
    let args = command_args(WebCommand::Timetree, &config).unwrap();
    let events: Mutex<Vec<IterationEvent>> = Mutex::new(vec![]);
    let progress = JobProgress::new(|event| {
      if let JobEvent::Iteration { data: iteration } = event {
        events.lock().push(iteration);
      }
    });
    run_command(&args, outdir.path(), &NoopCancel, &progress, &progress).unwrap();
    let summary: Vec<(f64, bool)> = events
      .into_inner()
      .iter()
      .map(|event| (event.clock_rate.0, event.r_squared.is_none()))
      .collect();
    assert_eq!(vec![(0.0008, true), (0.0008, true)], summary);
  }

  #[test]
  fn test_iteration_event_serializes_non_finite_values_as_strings() {
    let event: IterationEvent = from_json_value(&json!({
      "iteration": 3,
      "n_diff": 0,
      "n_resolved": 0,
      "max_time_change": 0.5,
      "n_date_presence_changes": 0,
      "log_lh_time": -10.5,
      "log_lh_coal": "inf",
      "clock_rate": 0.001,
    }))
    .unwrap();
    assert_eq!(
      json!({
      "iteration": 3,
      "n_diff": 0,
      "n_resolved": 0,
      "max_time_change": 0.5,
      "n_date_presence_changes": 0,
      "log_lh_time": -10.5,
      "log_lh_coal": "inf",
      "clock_rate": 0.001,
      }),
      to_json_value(&event).unwrap()
    );
  }

  mod helpers {
    use serde_json::{Value, json};
    use std::path::Path;

    pub(super) fn timetree_config(outdir: &Path) -> Value {
      let zika = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/zika/20");
      json!({
        "tree": zika.join("tree.nwk"),
        "metadata": zika.join("metadata.tsv"),
        "alignment": [zika.join("aln.fasta.xz")],
        "max_iter": 2,
        "seed": 7,
        "output_all": outdir,
        "output_selection": ["tracelog"],
      })
    }
  }
}
