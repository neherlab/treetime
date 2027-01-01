use crate::yaml::yaml_document;
use app_output::output_plan::{OutputSelection, ResolvedOutputs};
#[cfg(feature = "clap")]
use clap::ValueHint;
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use schemars::JsonSchema;
use std::io::Write;
use std::path::{Path, PathBuf};
use treetime::partition::layout_export::export_partition_layout;
use treetime::partition::resolve::PartitionPlan;
use treetime::partition::share::ShareGroup;
use treetime::progress::LogSink;
use treetime::progress_info;
use treetime_schema::{schema_defaults, skip_serializing_optionals};
use treetime_utils::io::file::write_file_with;
use treetime_utils::io::json::{JsonPretty, json_write_file, to_json_value};

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct PartitionLayoutOutputArgs {
  /// Path to output the finalized partition layout configuration (YAML, or JSON for `.json` paths).
  ///
  /// Writes a reusable TreeTime configuration containing the finalized `alignment` site ranges (including any
  /// empirically discovered hypervariable partition) and active `shared_params` groups without fixing substitution
  /// model parameters. Pass the file to `--config` in a later run to replay the exact frozen layout while refitting
  /// models and without re-running empirical discovery.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, value_hint = ValueHint::FilePath, help_heading = "Output")
  )]
  #[schemars(extend("x-path" = "output"))]
  pub output_partitions: Option<PathBuf>,
}

pub(crate) fn write_partition_layout_output(
  resolved: &ResolvedOutputs,
  alignments: &[PathBuf],
  plans: &[PartitionPlan],
  share_groups: &[ShareGroup],
  log: &dyn LogSink,
) -> Result<(), Report> {
  let Some(path) = resolved.path(OutputSelection::Partitions) else {
    return Ok(());
  };
  let resolved_alignments: Vec<PathBuf> = alignments
    .iter()
    .map(|alignment| normalize_alignment_path(alignment))
    .collect::<Result<_, _>>()?;
  let alignment_refs: Vec<&Path> = resolved_alignments.iter().map(PathBuf::as_path).collect();
  let export = export_partition_layout(&alignment_refs, plans, share_groups)?;
  if is_json_output_path(path) {
    json_write_file(path, &export, JsonPretty(true))?;
  } else {
    let value = to_json_value(&export)?;
    let yaml = yaml_document(&value)?;
    write_file_with(path, |writer| {
      writer
        .write_all(yaml.as_bytes())
        .wrap_err("When writing the partition layout configuration")
    })
    .wrap_err_with(|| format!("When writing the partition layout to '{}'", path.display()))?;
  }
  progress_info!(
    log,
    "Wrote partition layout configuration to {path}",
    path = path.display()
  );
  Ok(())
}

fn normalize_alignment_path(path: &Path) -> Result<PathBuf, Report> {
  if path == Path::new("-") || path.is_absolute() {
    return Ok(path.to_path_buf());
  }
  std::path::absolute(path).wrap_err_with(|| format!("When resolving alignment path '{}'", path.display()))
}

fn is_json_output_path(path: &Path) -> bool {
  let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
    return false;
  };
  let stripped = [".gz", ".bz2", ".xz", ".zst"]
    .iter()
    .find_map(|suffix| name.strip_suffix(suffix))
    .unwrap_or(name);
  stripped
    .rsplit_once('.')
    .is_some_and(|(_, ext)| ext.eq_ignore_ascii_case("json"))
}
