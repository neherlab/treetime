#[cfg(test)]
mod tests {
  use crate::build::error::TreeBuildError;
  use crate::error::{NoPositiveRateRoot, input_error, is_input_error};
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::io;
  use treetime_utils::make_report;

  #[rustfmt::skip]
  #[rstest]
  #[case::input_error(          input_error("Reroot tip not found: X").wrap_err("When rerooting"),                     true)]
  #[case::no_positive_rate_root(Report::new(NoPositiveRateRoot).wrap_err("When fitting the clock"),                    true)]
  #[case::tree_build_record(    Report::new(TreeBuildError::TooFewSequences { count: 1 }).wrap_err("When building"),   true)]
  #[case::read_failure(         Report::new(io::Error::other("read interrupted")).wrap_err("alignment"),              false)]
  #[case::read_failure_of_build(Report::new(io::Error::other("read interrupted")).wrap_err(TreeBuildError::TooFewSequences { count: 0 }), false)]
  #[case::unmarked(             make_report!("Cannot divide by empty distribution"),                                   false)]
  #[trace]
  fn test_error_is_input_error_reads_the_markers(#[case] report: Report, #[case] expected: bool) {
    assert_eq!(expected, is_input_error(&report));
  }
}
