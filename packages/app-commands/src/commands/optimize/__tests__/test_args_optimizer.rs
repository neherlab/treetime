#[cfg(test)]
mod tests {
  use crate::commands::optimize::args::BranchOptMethodCli;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime::optimize::params::BranchOptMethod;

  #[rustfmt::skip]
  #[rstest]
  #[case::brent( BranchOptMethodCli::Brent,  BranchOptMethod::Brent)]
  #[case::newton(BranchOptMethodCli::Newton, BranchOptMethod::Newton)]
  #[trace]
  fn test_args_optimizer_converts_to_core(#[case] cli: BranchOptMethodCli, #[case] expected: BranchOptMethod) {
    assert_eq!(expected, BranchOptMethod::from(cli));
  }
}
