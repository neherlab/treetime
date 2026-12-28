#[cfg(test)]
mod tests {
  use crate::progress::NoopProgress;
  use crate::test_utils::empty_time_inference;
  use crate::test_utils::jc69_input_branch_model;
  use crate::timetree::convergence::metrics::{IterationClock, NODE_TIME_TOLERANCE_YEARS};
  use crate::timetree::convergence::node_times::NodeTimeChange;
  use crate::timetree::convergence::optimizer::TimetreeOptimizer;
  use eyre::Report;
  use itertools::Itertools;
  use parking_lot::Mutex;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::sync::Arc;

  #[rustfmt::skip]
  #[rstest]
  #[case::quiet_first_round(       5, &[(0, 0, None)])]
  #[case::node_times_still_move(   5, &[(0, 0, Some(10.0)), (0, 0, Some(0.1))])]
  #[case::resolved_polytomies(     5, &[(0, 3, None), (0, 0, None)])]
  #[case::sequence_changes(        5, &[(10, 0, None), (3, 0, None), (0, 0, None)])]
  #[case::max_iterations(          3, &[(10, 0, None), (10, 0, None), (10, 0, None)])]
  #[trace]
  fn test_optimizer_stops_after_the_first_quiet_round_or_at_max_iterations(
    #[case] max_iter: usize,
    #[case] rounds: &[(usize, usize, Option<f64>)],
  ) -> Result<(), Report> {
    let graph = helpers::empty_graph();
    let inference = empty_time_inference(&graph);
    let mut optimizer = TimetreeOptimizer::new(max_iter);

    for &(n_diff, n_resolved, moved) in rounds {
      assert!(optimizer.next_iter(&NoopProgress).is_some());
      let change = moved.map_or_else(NodeTimeChange::default, |factor| helpers::moved_by(factor * NODE_TIME_TOLERANCE_YEARS));
      optimizer.record(
        n_diff,
        n_resolved,
        change,
        &graph,
        &jc69_input_branch_model(1000),
        &inference,
        None,
        helpers::fixed_clock(),
        &NoopProgress,
      )?;
    }

    assert!(optimizer.next_iter(&NoopProgress).is_none());
    let n_diffs = rounds.iter().map(|&(n_diff, ..)| n_diff).collect_vec();
    assert_eq!(
      (rounds.len(), n_diffs),
      (optimizer.i, optimizer.trace.iter().map(|metrics| metrics.n_diff).collect_vec())
    );
    Ok(())
  }

  #[test]
  fn test_optimizer_trace_sink_receives_each_iteration_with_its_clock() -> Result<(), Report> {
    let graph = helpers::empty_graph();
    let inference = empty_time_inference(&graph);
    let records = Arc::new(Mutex::new(vec![]));
    let mut sink = helpers::RecordingSink(Arc::clone(&records));
    let mut optimizer = TimetreeOptimizer::new(3).with_trace_sink(&mut sink);

    assert!(optimizer.next_iter(&NoopProgress).is_some());
    optimizer.record(
      5,
      1,
      NodeTimeChange::default(),
      &graph,
      &jc69_input_branch_model(1000),
      &inference,
      None,
      IterationClock {
        clock_rate: 2e-3,
        r_squared: Some(0.25),
      },
      &NoopProgress,
    )?;

    assert!(optimizer.next_iter(&NoopProgress).is_some());
    optimizer.record(
      0,
      0,
      NodeTimeChange::default(),
      &graph,
      &jc69_input_branch_model(1000),
      &inference,
      None,
      helpers::fixed_clock(),
      &NoopProgress,
    )?;

    let summary: Vec<(usize, usize, usize, IterationClock)> = records
      .lock()
      .iter()
      .map(|record| {
        (
          record.iteration,
          record.metrics.n_diff,
          record.metrics.n_resolved,
          record.clock,
        )
      })
      .collect();
    assert_eq!(
      vec![
        (
          1,
          5,
          1,
          IterationClock {
            clock_rate: 2e-3,
            r_squared: Some(0.25)
          }
        ),
        (2, 0, 0, helpers::fixed_clock()),
      ],
      summary
    );
    Ok(())
  }

  mod helpers {
    use crate::timetree::convergence::metrics::{IterationClock, IterationRecord};
    use crate::timetree::convergence::node_times::NodeTimeChange;
    use crate::timetree::convergence::optimizer::TraceSink;
    use eyre::Report;
    use parking_lot::Mutex;
    use std::sync::Arc;
    use treetime_graph::graph::Graph;

    pub(super) struct RecordingSink(pub(crate) Arc<Mutex<Vec<IterationRecord>>>);

    impl TraceSink for RecordingSink {
      fn emit(&mut self, record: &IterationRecord) -> Result<(), Report> {
        self.0.lock().push(record.clone());
        Ok(())
      }
    }

    pub(super) const fn fixed_clock() -> IterationClock {
      IterationClock {
        clock_rate: 1e-3,
        r_squared: None,
      }
    }

    pub(super) fn moved_by(years: f64) -> NodeTimeChange {
      NodeTimeChange {
        max: Some(years),
        rms: Some(years),
        date_presence_changes: 0,
      }
    }

    pub(super) fn empty_graph() -> Graph {
      let mut graph = Graph::new();
      graph.add_node();
      graph.build().expect("build graph");
      graph
    }
  }
}
