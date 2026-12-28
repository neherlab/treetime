#[cfg(feature = "clap")]
use clap::ValueHint;
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::path::PathBuf;
use treetime_io::csv::{default_metadata_delimiters, default_name_candidates};
use treetime_schema::{schema_defaults, skip_serializing_optionals};

const DEFAULT_DATE_FORMAT: &str = "%Y-%m-%d";

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct MetadataArgs {
  /// Metadata table (CSV or TSV) with one row per sample
  ///
  /// `--metadata-id-columns` names the column that links a row to a tree tip. The other columns hold the data of the
  /// sample, such as its sampling date or its traits. A path that ends in `.gz`, `.bz2`, `.xz`, or `.zst` reads a
  /// compressed file.
  #[cfg_attr(feature = "clap", clap(long, short = 'm', help_heading = "Input data"))]
  #[cfg_attr(feature = "clap", clap(value_hint = ValueHint::FilePath))]
  #[schemars(extend("x-path" = "input"))]
  pub metadata: Option<PathBuf>,
}

/// Metadata identity and delimiter options shared by every command that reads a metadata table.
///
/// `--metadata-id-columns` lists the candidate columns holding the taxon
/// identifier that links a metadata row to a tree tip; the first column present in the header wins.
/// Matching is case-insensitive. `--metadata-delimiters` lists
/// candidate field separators; the delimiter actually present in the file is used.
#[derive(Debug, Clone, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct MetadataIdArgs {
  /// Candidate column name(s) holding the taxon identifier that links metadata to tree tips
  ///
  /// The first listed column that is present in the header is used. Matching is case-insensitive.
  #[default(_code = "default_name_candidates()")]
  #[cfg_attr(
    feature = "clap",
    clap(
      long, hide_short_help = true,
      num_args = 1..,
      value_delimiter = ',',
      value_name = "COLUMN",
      default_values_t = default_name_candidates(),
      help_heading = "Input data",
    )
  )]
  pub metadata_id_columns: Vec<String>,

  /// Candidate field delimiter(s) for the metadata table
  ///
  /// The delimiter actually present in the file is used. Defaults to comma, tab, and semicolon.
  #[default(_code = "default_metadata_delimiters()")]
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, num_args = 1.., value_name = "CHAR", default_values_t = default_metadata_delimiters(), help_heading = "Input data")
  )]
  pub metadata_delimiters: Vec<char>,
}

/// Sampling-date column and parsing options shared by the time-aware commands.
///
/// `--date-column` overrides auto-detection of the column holding sampling dates; when omitted, the
/// leftmost column whose name contains `date` (case-insensitive) is used. `--date-format` is tried
/// before the built-in formats, also for dates with unknown digits written as X; numeric, ISO, and
/// uncertain dates parse regardless.
#[derive(Debug, Clone, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct DateColumnArgs {
  /// Label of the column to be used as sampling date (auto-detected when omitted)
  #[cfg_attr(feature = "clap", clap(long, value_name = "COLUMN", help_heading = "Input data"))]
  pub date_column: Option<String>,

  /// Format used to parse string sampling dates (numeric, ISO, and uncertain dates parse regardless)
  ///
  /// The format is tried before the built-in formats, also for dates with unknown digits written as X: with %m/%d/%Y, 07/XX/2024 is a date in July 2024.
  #[default(DEFAULT_DATE_FORMAT.to_owned())]
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, value_name = "FORMAT", default_value = DEFAULT_DATE_FORMAT, help_heading = "Input data"))]
  pub date_format: String,

  /// Give samples with an invalid date, such as 2021-02-29, no date instead of stopping
  ///
  /// A date is invalid when its day or month lies outside the calendar (2021-02-29, 2024-13), when a range ends before it begins (2024-01-03/2024-01-01, [2006:2004]), when other text than a range separator stands between two dates (2024-01-01 until 2024-01-03), or when a numeric range lacks a finite bound ([2004:], [2004:inf]). Without this flag the run stops and names each such sample and cell; with it, the run names them in a warning.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, help_heading = "Input data"))]
  pub allow_invalid_dates: bool,
}

#[derive(Debug, Clone)]
pub(crate) struct MetadataInput {
  pub(crate) path: PathBuf,
  pub(crate) id_columns: Vec<String>,
  pub(crate) delimiters: Vec<char>,
}
