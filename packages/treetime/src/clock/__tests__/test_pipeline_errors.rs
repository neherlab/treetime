#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::clock::pipeline::{self, ClockInput, ClockParams};
  use crate::clock::prune_tips::PruneTips;
  use crate::error::OperationError;
  use crate::progress::{NoopProgress, RunWarning, RunWarningKind};
  use crate::test_utils::{RecordingLog, dates_by_node};
  use eyre::Report;
  use indoc::indoc;
  use maplit::btreemap;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::date::DateConstraint;
  use treetime_utils::error::report_to_string;
  use treetime_utils::{o, pretty_assert_ulps_eq};

  #[rustfmt::skip]
  #[rstest]
  #[case::missing( ("(A,B:0,C:2)R;",    false), "R -> A: missing")]
  #[case::mixed(   ("(A,B:-1,C:2)R;",   false), "R -> A: missing\n  R -> B: -1")]
  #[case::negative(("(A:0,B:-1,C:2)R;", true),  "R -> B: -1")]
  #[trace]
  fn test_pipeline_rejects_invalid_branch_lengths_before_the_fit(
    #[case] (tree, allow_missing): (&str, bool),
    #[case] edges: &str,
  ) {
    let result = helpers::fit_lengths(tree, allow_missing, &NoopProgress);
    let Err(OperationError::InvalidInput(report)) = result else {
      panic!("expected invalid branch lengths to stop the fit");
    };
    let expected = format!(
      "The clock fit requires finite, non-negative branch lengths. The flag --allow-missing-branch-lengths counts \
       missing lengths as zero. Invalid edges:\n  {edges}"
    );
    assert_eq!(expected, report_to_string(&report));
  }

  #[test]
  fn test_pipeline_counts_missing_lengths_as_zero_and_warns_for_each_missing_edge() -> Result<(), Report> {
    let log = RecordingLog::default();
    let output = helpers::fit_lengths("((A,B:0)X,C:2)R;", true, &log)?;

    pretty_assert_ulps_eq!(1.0, output.clock_model.clock_rate(), max_ulps = 4);
    let expected = RunWarning {
      kind: RunWarningKind::MissingBranchLengths,
      message: indoc! {r#"
        The clock fit counts missing branch lengths as zero on these edges:
          X -> A: missing
          R -> X: missing"#}
      .to_owned(),
      names: vec![o!("A"), o!("X")],
    };
    assert_eq!(vec![expected], log.run_warnings());
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::same_dates(     btreemap! { o!("A") => 2000.0, o!("B") => 2000.0, o!("C") => 2000.0 }, "No variation in sampling dates! Please specify your clock rate explicitly.")]
  #[case::no_dates(       btreemap! {},                                                             "No valid date information found: no node of the tree has a usable date in the dates input"   )]
  #[trace]
  fn test_pipeline_errors_classify_data_problems_as_invalid_input(
    #[case] dates: BTreeMap<String, f64>,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let parsed = nwk_read(b"((A:0.1,B:0.2)X:0.1,C:0.3)root;".as_slice())?;
    let names = parsed.names.clone();
    let dates = dates_by_node(
      dates.into_iter().map(|(name, date)| (name, Some(DateConstraint::exact(date)))),
      &parsed.graph,
      &names,
    );
    let params = ClockParams {
      clock_filter: 3.0,
      allow_negative_rate: false,
      allow_missing_branch_lengths: false,
      reroot_spec: None,
      prune_tips: PruneTips::default(),
    };
    let input = ClockInput {
      graph: parsed.graph,
      names,
      dates,
      branch_lengths: parsed.branch_lengths,
    };

    let result = pipeline::run(&params, input, &NoopCancel, &NoopProgress, &NoopProgress);

    let Err(OperationError::InvalidInput(report)) = result else {
      panic!("a data problem must be classified as invalid input");
    };
    assert_eq!(expected, report_to_string(&report));
    Ok(())
  }

  #[test]
  fn test_pipeline_errors_prefilter_requires_a_positive_rate_also_when_negative_rates_are_allowed() -> Result<(), Report>
  {
    let result = helpers::run_negative_rate_tree(3.0);

    let Err(OperationError::InvalidInput(report)) = result else {
      panic!("a tree without a positive-rate root must fail the clock fit of the outlier filter as invalid input");
    };
    assert_eq!(
      "The clock fit of the outlier filter requires a positive clock rate, also with --allow-negative-rate. Run with \
       --clock-filter=0 to skip the outlier filter: Clock rate is negative for all root positions. The data may lack \
       temporal signal. Please specify --clock-rate explicitly.",
      report_to_string(&report)
    );
    Ok(())
  }

  #[test]
  fn test_pipeline_errors_negative_rate_is_allowed_without_the_outlier_filter() -> Result<(), Report> {
    let output = helpers::run_negative_rate_tree(0.0).map_err(OperationError::into_report)?;

    assert!(
      output.clock_model.clock_rate() < 0.0,
      "the tree has no positive-rate root, got rate {:.6e}",
      output.clock_model.clock_rate()
    );
    Ok(())
  }

  mod helpers {
    use crate::cancel::NoopCancel;
    use crate::clock::pipeline::{self, ClockInput, ClockOutput, ClockParams};
    use crate::clock::prune_tips::PruneTips;
    use crate::error::OperationError;
    use crate::progress::{LogSink, NoopProgress};
    use crate::reroot::params::RerootSpec;
    use crate::test_utils::dates_by_node;
    use maplit::btreemap;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::date::DateConstraint;
    use treetime_utils::o;

    const NEGATIVE_RATE_TREE: &str = "((A:0.1,B:0.2)AB:0.1,(C:0.2,D:0.12)CD:0.05)root;";

    pub(super) fn fit_lengths(
      tree: &str,
      allow_missing_branch_lengths: bool,
      log: &dyn LogSink,
    ) -> Result<ClockOutput, OperationError> {
      let parsed = nwk_read(tree.as_bytes()).map_err(OperationError::InvalidInput)?;
      let dates = [("A", 2000.0), ("B", 2001.0), ("C", 2002.0)]
        .map(|(name, date)| (name.to_owned(), Some(DateConstraint::exact(date))));
      let params = ClockParams {
        clock_filter: 0.0,
        allow_negative_rate: false,
        allow_missing_branch_lengths,
        reroot_spec: None,
        prune_tips: PruneTips::default(),
      };
      let input = ClockInput {
        dates: dates_by_node(dates, &parsed.graph, &parsed.names),
        names: parsed.names,
        graph: parsed.graph,
        branch_lengths: parsed.branch_lengths,
      };
      pipeline::run(&params, input, &NoopCancel, &NoopProgress, log)
    }

    pub(super) fn run_negative_rate_tree(clock_filter: f64) -> Result<ClockOutput, OperationError> {
      let parsed = nwk_read(NEGATIVE_RATE_TREE.as_bytes()).map_err(OperationError::InvalidInput)?;
      let names = parsed.names.clone();
      let dates = btreemap! {
        o!("A") => Some(DateConstraint::exact(2017.0)),
        o!("B") => Some(DateConstraint::exact(2005.0)),
        o!("C") => Some(DateConstraint::exact(2010.0)),
        o!("D") => Some(DateConstraint::exact(2022.0)),
      };
      let params = ClockParams {
        clock_filter,
        allow_negative_rate: true,
        allow_missing_branch_lengths: false,
        reroot_spec: Some(RerootSpec::default()),
        prune_tips: PruneTips::default(),
      };
      let input = ClockInput {
        dates: dates_by_node(dates, &parsed.graph, &names),
        names: names.clone(),
        graph: parsed.graph,
        branch_lengths: parsed.branch_lengths,
      };
      pipeline::run(&params, input, &NoopCancel, &NoopProgress, &NoopProgress)
    }
  }
}
