use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use treetime_schema::schema_defaults;

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize, clap::Args)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
pub struct ZeroBasedArgs {
  /// Report sequence positions counted from 0 instead of 1.
  ///
  /// Applies to the mutations in the comments of Newick and Nexus trees and to the positions of the homoplasy
  /// report. Auspice JSON, augur node data, and UShER MAT outputs count from 1, as their formats require. An input
  /// table with positions, such as `--drms`, is always counted from 1.
  #[clap(long, hide_short_help = true, help_heading = "Input data")]
  pub zero_based: bool,
}
