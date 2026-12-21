use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use treetime_schema::schema_defaults;

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct ImputeMissingDataArgs {
  /// Resolve ambiguous and unknown tip states. Gaps of the input stay gaps.
  ///
  /// Parsimony uses the chosen Fitch state for an ambiguous call, sparse marginal reconstruction the most likely
  /// compatible state. Where a tip has no data, both copy the state of its parent, also a gap. Dense marginal
  /// reconstruction calls the most likely state of the tip posterior at every ambiguous or unknown site, so it writes
  /// no gap there.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, help_heading = "Ancestral reconstruction")
  )]
  pub impute_missing_data: bool,
}

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct TipSequenceArgs {
  /// Emit reconstructed leaf (tip) sequences in addition to internal nodes.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, help_heading = "Ancestral reconstruction")
  )]
  pub include_leaves: bool,

  /// Enable both `--include-leaves` and `--impute-missing-data` to emit reconstructed tips.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, help_heading = "Ancestral reconstruction")
  )]
  pub reconstruct_tip_states: bool,

  /// Include branch mutations from or to the fully ambiguous state (`N` for nucleotides, `X` for amino acids).
  ///
  /// By default these mutations are omitted from the branch mutations of the Newick and Nexus annotations, the Auspice
  /// JSON, and the `muts` and `aa_muts` lists of augur node data. Other ambiguity codes, such as `K` or `R`, are always
  /// reported. The flag does not affect the MAT outputs, which store `N` as missing data and never contain these
  /// mutations.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, help_heading = "Ancestral reconstruction")
  )]
  pub report_ambiguous: bool,
}
