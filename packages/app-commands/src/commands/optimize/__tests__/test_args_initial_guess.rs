#[cfg(test)]
mod tests {
  use crate::commands::optimize::args::InitialGuessModeCli;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime::optimize::params::InitialGuessMode;

  #[rustfmt::skip]
  #[rstest]
  #[case::auto(  InitialGuessModeCli::Auto,   InitialGuessMode::Auto)]
  #[case::always(InitialGuessModeCli::Always, InitialGuessMode::Always)]
  #[case::never( InitialGuessModeCli::Never,  InitialGuessMode::Never)]
  #[trace]
  fn test_args_initial_guess_converts_to_core(#[case] cli: InitialGuessModeCli, #[case] expected: InitialGuessMode) {
    assert_eq!(expected, InitialGuessMode::from(cli));
  }
}
