#[cfg(test)]
mod tests {
  use eyre::Report;
  use helpers::run_on_threads;
  use pretty_assertions::assert_eq;

  #[test]
  fn test_pipeline_determinism_output_is_equal_across_thread_counts() -> Result<(), Report> {
    let expected = run_on_threads(1)?;

    let actual = run_on_threads(4)?;

    assert_eq!(expected, actual);
    Ok(())
  }

  mod helpers {
    use crate::cancel::NoopCancel;
    use crate::progress::NoopProgress;
    use crate::test_utils::{timetree_cell, timetree_cell_params};
    use crate::timetree::coalescent_timescale::CoalescentMode;
    use crate::timetree::params::TimetreeParams;
    use crate::timetree::pipeline;
    use eyre::Report;
    use rayon::ThreadPoolBuilder;

    pub(super) fn run_on_threads(threads: usize) -> Result<String, Report> {
      let spec = timetree_cell(1)?;
      let input = spec.simulate()?.timetree_cell_input(spec.length)?;
      let params = TimetreeParams {
        coalescent: CoalescentMode::Constant,
        ..timetree_cell_params()
      };
      let output = ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?
        .install(|| pipeline::run(&params, input, None, None, &NoopCancel, &NoopProgress, &NoopProgress))?;
      Ok(format!(
        "{:#?}",
        (
          &output.node_dates,
          &output.branch_lengths,
          &output.date_branch_lengths,
          &output.clock_model,
          &output.confidence_intervals,
          &output.coalescent,
        )
      ))
    }
  }
}
