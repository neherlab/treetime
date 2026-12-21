#[cfg(test)]
mod tests {
  use crate::optimize::loop_history::{BestIteration, ConvergenceReason, TopologyHistory};
  use helpers::{Change, record_all};
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::converged_across_a_change(  &[-100.0, -90.0], &[-90.0005],         None                              )]
  #[case::oscillating_across_a_change(&[-100.0, -90.0], &[-100.0005],        None                              )]
  #[case::worsened_across_a_change(   &[-100.0, -90.0], &[-95.0],            None                              )]
  #[case::converged_within_topology(  &[],              &[-90.0, -90.0005],  Some(ConvergenceReason::Converged))]
  #[trace]
  fn test_loop_history_judges_the_stop_only_on_likelihoods_of_the_current_topology(
    #[case] before_change: &[f64],
    #[case] after_change: &[f64],
    #[case] expected: Option<ConvergenceReason>,
  ) {
    let mut history = TopologyHistory::new(1e-3);
    record_all(&mut history, 0, before_change);
    history.topology_changed_after_fit();

    let actual = record_all(&mut history, before_change.len(), after_change);

    assert_eq!(expected, actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::a_later_iteration_after_a_change_after_the_fit(  Change::AfterFit,  &[-50.0, -60.0], Some(3))]
  #[case::only_the_iteration_after_a_change_after_the_fit( Change::AfterFit,  &[-50.0],        None   )]
  #[case::the_iteration_after_a_change_before_the_fit(     Change::BeforeFit, &[-50.0, -60.0], Some(2))]
  #[trace]
  fn test_loop_history_keeps_as_best_only_iterations_with_lengths_fitted_to_the_topology(
    #[case] change: Change,
    #[case] after_change: &[f64],
    #[case] expected: Option<usize>,
  ) {
    let mut history = TopologyHistory::new(1e-3);
    record_all(&mut history, 0, &[-100.0, -90.0]);
    change.apply(&mut history);

    record_all(&mut history, 2, after_change);

    assert_eq!(expected, history.into_best().as_ref().map(BestIteration::iteration));
  }

  mod helpers {
    use crate::optimize::indel::EdgeIndels;
    use crate::optimize::loop_history::{ConvergenceReason, TopologyHistory};
    use crate::partition::set::PartitionSet;
    use treetime_graph::key_map::EdgeMap;
    use treetime_primitives::LogLh;

    #[derive(Clone, Copy, Debug)]
    pub(super) enum Change {
      BeforeFit,
      AfterFit,
    }

    impl Change {
      pub(super) fn apply(self, history: &mut TopologyHistory) {
        match self {
          Self::BeforeFit => history.topology_changed_before_fit(),
          Self::AfterFit => history.topology_changed_after_fit(),
        }
      }
    }

    pub(super) fn record_all(
      history: &mut TopologyHistory,
      first_iteration: usize,
      log_lhs: &[f64],
    ) -> Option<ConvergenceReason> {
      let branch_lengths = EdgeMap::new();
      let partitions = PartitionSet::Sparse(vec![]);
      log_lhs.iter().enumerate().fold(None, |_, (i, &log_lh)| {
        history.record(
          first_iteration + i,
          LogLh::new(log_lh),
          &branch_lengths,
          &partitions,
          &EdgeIndels::Excluded,
        )
      })
    }
  }
}
