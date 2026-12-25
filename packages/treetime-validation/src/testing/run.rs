use crate::algorithms::{ConvolutionAlgorithm, MultiplicationAlgorithm, Selection};
use crate::testing::test_suites::test_suites::TestSuiteName;
use clap::Parser;
use eyre::Report;

pub fn run_validation_tests() -> Result<(), Report> {
  let mut args = Args::parse();
  args.test_suites = TestSuiteName::expand(&args.test_suites);
  args.conv_algorithms = ConvolutionAlgorithm::expand(&args.conv_algorithms);
  args.mult_algorithms = MultiplicationAlgorithm::expand(&args.mult_algorithms);
  for suite_name in &args.test_suites {
    suite_name.run_tests(&args)?;
  }
  Ok(())
}

#[derive(Parser, Clone)]
#[command(
  name = "validation-test",
  about = "Validation test framework for convolution and multiplication algorithms",
  version
)]
pub struct Args {
  #[arg(long, value_delimiter = ',', default_values_t = TestSuiteName::all(), help_heading = "Test Selection")]
  pub(crate) test_suites: Vec<TestSuiteName>,

  #[arg(long, default_value = "all", help_heading = "Test Selection")]
  pub(crate) test_cases: String,

  #[arg(
    long,
    default_value_t = 0.5,
    help_heading = "Test Selection",
    help = "Run test cases with slowness <= this threshold (0.0-1.0)"
  )]
  pub(crate) slowness: f64,

  #[arg(long, value_delimiter = ',', default_values_t = ConvolutionAlgorithm::all(), help_heading = "Algorithms")]
  pub(crate) conv_algorithms: Vec<ConvolutionAlgorithm>,

  #[arg(long, value_delimiter = ',', default_values_t = MultiplicationAlgorithm::all(), help_heading = "Algorithms")]
  pub(crate) mult_algorithms: Vec<MultiplicationAlgorithm>,

  #[arg(long, default_value = "tmp/testing", help_heading = "Output")]
  pub(crate) output_dir: String,

  #[arg(
    long,
    help_heading = "Output",
    help = "Show detailed output including per-test metrics"
  )]
  pub(crate) verbose: bool,

  #[arg(
    long,
    help_heading = "Output",
    help = "List available test cases without running tests"
  )]
  pub(crate) list_cases: bool,
}
