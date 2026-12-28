#[cfg(feature = "clap")]
use clap::ValueHint;
use smart_default::SmartDefault;
use std::path::PathBuf;

#[derive(Debug, Clone, SmartDefault)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct ConfigArgs {
  /// Config file (YAML or JSON) with the settings of the command
  ///
  /// Command-line flags take precedence over the file. A relative path in the file resolves from the folder of the
  /// file, and from the working directory for standard input; a relative path in a flag resolves from the working
  /// directory. A path that ends in `.gz`, `.bz2`, `.xz`, or `.zst` reads a compressed file. Use `-` to read
  /// uncompressed input from standard input (stdin).
  #[cfg_attr(feature = "clap", clap(long, value_hint = ValueHint::FilePath, help_heading = "Config"))]
  pub config: Option<PathBuf>,

  /// Print the effective settings as a config file and list the planned output files, then stop without reading the
  /// tree, the alignments and the other data inputs, and without writing files
  ///
  /// The dry run makes the checks of the settings that the run makes before it reads the data, and stops with the same
  /// error.
  ///
  /// When an alignment item sets `partitions` or `annotation`, the dry run also reads the annotations and lists the
  /// partitions with their site counts and share groups, the CDSs of each annotation, and the notes of the annotation
  /// reader. It reads no alignment: the site counts come from the `##sequence-region` lines of the annotation, and an
  /// item without annotation lists its rules, whose site counts the run reports at its start.
  #[cfg_attr(feature = "clap", clap(long, help_heading = "Config"))]
  pub dry_run: bool,
}
