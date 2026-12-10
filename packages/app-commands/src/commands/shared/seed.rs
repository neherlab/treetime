use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use treetime::progress::LogSink;
use treetime::progress_info;
use treetime_schema::{schema_defaults, skip_serializing_optionals};

/// Seed of the random number generator, shared by every command that has a random step.
#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct SeedArgs {
  /// Random seed
  ///
  /// Without a seed, a run with a random step draws one and logs it, so the run can be reproduced.
  #[cfg_attr(feature = "clap", clap(long, help_heading = "Reproducibility"))]
  pub seed: Option<u64>,
}

impl SeedArgs {
  pub fn resolve(seed: Option<u64>, random_steps: &[&str], log: &dyn LogSink) -> u64 {
    let seed = seed.unwrap_or_else(rand::random);
    if !random_steps.is_empty() {
      let steps = random_steps.join(" and ");
      let mut chars = steps.chars();
      let steps: String = chars
        .next()
        .into_iter()
        .flat_map(char::to_uppercase)
        .chain(chars)
        .collect();
      let verb = if random_steps.len() == 1 { "is" } else { "are" };
      progress_info!(
        log,
        "{steps} {verb} stochastic; seed {seed} (pass --seed to reproduce this run)"
      );
    }
    seed
  }
}
