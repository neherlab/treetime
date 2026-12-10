use app_commands::command::RawConfig;
use app_commands::config::cli_rules::cli_rule_diagnostics;
use app_commands::config::load::{invalid_setting_report, load_config_document, read_settings};
use app_commands::config::schema::command_schema;
use app_commands::config::schema_check::schema_diagnostics;
use app_commands::config::source::{ConfigSource, RawDiagnostic, pointer_keys, render_and_bail, setting_path};
use clap::parser::ValueSource;
use clap::{Arg, ArgMatches, Command};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use serde_json::Value;
use std::collections::BTreeSet;
use std::env;
use std::path::{Path, PathBuf};
use treetime_utils::io::file::is_path_stdin;
use treetime_utils::io::fs::{absolute_path, read_file_to_string};
use treetime_utils::io::json::to_json_value;
use treetime_utils::make_report;

pub(crate) fn overlay_config<T: RawConfig>(
  args: &mut T,
  matches: &ArgMatches,
  cleared: &BTreeSet<&str>,
) -> Result<(), Report> {
  let explicit: BTreeSet<String> = matches
    .ids()
    .filter(|id| matches.value_source(id.as_str()) == Some(ValueSource::CommandLine))
    .map(|id| id.to_string())
    .collect();
  let cli = to_json_value(&&*args)?;

  let Some(config_path) = matches.get_one::<PathBuf>("config") else {
    return check_settings::<T>(None, &cli, &cli, &explicit);
  };

  let text = read_file_to_string(config_path)?;
  let source = ConfigSource::new(config_path.display().to_string(), text.clone());
  let base = config_folder(config_path)?;
  let mut merged = load_config_document::<T>(&source, &text, Some(&base))?;
  clear_settings(&mut merged, cleared);
  apply_cli_overrides(&mut merged, &cli, &explicit);

  check_settings::<T>(Some(&source), &merged, &cli, &explicit)?;

  *args = read_settings::<T>(&merged)
    .map_err(|report| invalid_setting_report(&source, report))?
    .with_cli_only_settings_of(args);
  Ok(())
}

pub(crate) fn config_folder(config_path: &Path) -> Result<PathBuf, Report> {
  if is_path_stdin(config_path) {
    return env::current_dir().wrap_err("When resolving the current directory");
  }
  let config_path = absolute_path(config_path)?;
  Ok(
    config_path
      .parent()
      .map_or_else(|| config_path.clone(), Path::to_path_buf),
  )
}

fn check_settings<T: RawConfig>(
  file: Option<&ConfigSource>,
  merged: &Value,
  cli: &Value,
  explicit: &BTreeSet<String>,
) -> Result<(), Report> {
  let mut diags = schema_diagnostics(merged, &command_schema::<T>(), false);
  if diags.is_empty() {
    let settings = merged
      .as_object()
      .ok_or_else(|| make_report!("a command configuration must be a mapping of settings"))?;
    diags = cli_rule_diagnostics(T::COMMAND, settings)?;
  }
  if diags.is_empty() {
    return Ok(());
  }
  let command = T::COMMAND.cli_command();
  let mut from_file = false;
  let diags = diags
    .into_iter()
    .map(|diag| {
      let Some(key) = command_line_key(diag.pointer.as_deref(), cli, explicit) else {
        from_file = true;
        return diag;
      };
      let in_file = diag
        .other_pointer
        .clone()
        .filter(|other| file.is_some() && command_line_key(Some(other), cli, explicit).is_none());
      match in_file {
        Some(other) => {
          from_file = true;
          RawDiagnostic {
            pointer: Some(other),
            ..diag
          }
        },
        None => command_line_diagnostic(diag, &key, &command),
      }
    })
    .collect_vec();
  match file {
    Some(source) if from_file => render_and_bail(source, "invalid configuration", diags),
    _ => render_and_bail(&ConfigSource::new("command line", ""), "invalid arguments", diags),
  }
}

fn command_line_key(pointer: Option<&str>, cli: &Value, explicit: &BTreeSet<String>) -> Option<String> {
  let mut node = cli;
  for key in pointer_keys(pointer?) {
    if explicit.contains(&key) {
      return Some(key);
    }
    node = node.get(&key).filter(|child| child.is_object())?;
  }
  None
}

fn command_line_diagnostic(diag: RawDiagnostic, key: &str, command: &Command) -> RawDiagnostic {
  let flag = command
    .get_arguments()
    .find(|arg| arg.get_id() == key)
    .and_then(Arg::get_long)
    .map_or_else(|| key.to_owned(), |long| format!("--{long}"));
  let path = diag.pointer.as_deref().map(setting_path).unwrap_or_default();
  let message = if path == key {
    format!("{flag}: {}", diag.message)
  } else {
    format!("{flag}: {path}: {}", diag.message)
  };
  RawDiagnostic {
    pointer: None,
    message,
    ..diag
  }
}

fn clear_settings(merged: &mut Value, cleared: &BTreeSet<&str>) {
  if let Value::Object(settings) = merged {
    settings.retain(|key, _| !cleared.contains(key.as_str()));
  }
}

fn apply_cli_overrides(merged: &mut Value, cli: &Value, explicit: &BTreeSet<String>) {
  let (Value::Object(merged), Value::Object(cli)) = (merged, cli) else {
    return;
  };
  for (key, cli_child) in cli {
    if explicit.contains(key) {
      merged.insert(key.clone(), cli_child.clone());
    } else if let (Some(merged_child @ Value::Object(_)), Value::Object(_)) = (merged.get_mut(key), cli_child) {
      apply_cli_overrides(merged_child, cli_child, explicit);
    }
  }
}

#[cfg(test)]
mod tests {
  use super::*;
  use pretty_assertions::assert_eq;
  use serde_json::json;

  fn ids(names: &[&str]) -> BTreeSet<String> {
    names.iter().map(|s| (*s).to_owned()).collect()
  }

  #[test]
  fn test_config_apply_cli_overrides_explicit_leaf_wins() {
    let mut merged = json!({ "tree": "from-config.nwk", "seed": 1 });
    let cli = json!({ "tree": "from-cli.nwk", "seed": 999 });
    apply_cli_overrides(&mut merged, &cli, &ids(&["tree"]));
    assert_eq!(json!({ "tree": "from-cli.nwk", "seed": 1 }), merged);
  }

  #[test]
  fn test_config_apply_cli_overrides_recurses_into_flatten_container() {
    let mut merged = json!({ "alignment": { "aln": "from-config.fasta", "vcf": null } });
    let cli = json!({ "alignment": { "aln": "from-cli.fasta", "vcf": null } });
    apply_cli_overrides(&mut merged, &cli, &ids(&["aln"]));
    assert_eq!(json!({ "alignment": { "aln": "from-cli.fasta", "vcf": null } }), merged);
  }

  #[test]
  fn test_config_apply_cli_overrides_no_explicit_keeps_config() {
    let config = json!({ "alignment": { "aln": "keep.fasta" }, "seed": 7 });
    let mut merged = config.clone();
    let cli = json!({ "alignment": { "aln": "ignored.fasta" }, "seed": 42 });
    apply_cli_overrides(&mut merged, &cli, &ids(&[]));
    assert_eq!(config, merged);
  }

  #[test]
  fn test_config_apply_cli_overrides_replaces_array_leaf_wholesale() {
    let mut merged = json!({ "cds_selection": ["a", "b", "c"] });
    let cli = json!({ "cds_selection": ["x"] });
    apply_cli_overrides(&mut merged, &cli, &ids(&["cds_selection"]));
    assert_eq!(json!({ "cds_selection": ["x"] }), merged);
  }

  mod end_to_end {
    use crate::cli::config::overlay_config;
    use crate::cli::treetime_cli::{TreetimeArgs, TreetimeCommands, resolve_args, treetime_parse_cli_args};
    use crate::run::run_command;
    use app_commands::commands::ancestral::args::{TreetimeAncestralArgs, TreetimeAncestralArgsRaw};
    use app_commands::commands::clock::args::TreetimeClockArgsRaw;
    use app_commands::commands::homoplasy::args::TreetimeHomoplasyArgsRaw;
    use app_commands::commands::mugration::args::TreetimeMugrationArgsRaw;
    use app_commands::commands::optimize::args::TreetimeOptimizeArgsRaw;
    use app_commands::commands::prune::args::TreetimePruneArgsRaw;
    use app_commands::commands::shared::alignment::AlignmentItem;
    use app_commands::commands::timetree::args::TreetimeTimetreeArgsRaw;
    use app_commands::commands::timetree::coalescent::CoalescentArg;
    use app_commands::config::source::InvalidConfig;
    use clap::{ColorChoice, CommandFactory, FromArgMatches};
    use indoc::indoc;
    use pretty_assertions::assert_eq;
    use rstest::rstest;
    use std::collections::BTreeSet;
    use std::fs;
    use std::path::{Path, PathBuf};
    use tempfile::tempdir;
    use treetime::progress::NoopProgress;
    use treetime_utils::error::report_to_string;
    use treetime_utils::{assert_error, o, pretty_assert_ulps_eq};

    fn parse_timetree(argv: &[&str]) -> TreetimeTimetreeArgsRaw {
      let matches = TreetimeArgs::command().get_matches_from(argv);
      let sub = matches.subcommand_matches("timetree").unwrap();
      let mut args = TreetimeTimetreeArgsRaw::from_arg_matches(sub).unwrap();
      overlay_config(&mut args, sub, &BTreeSet::new()).unwrap();
      args
    }

    fn write_config(dir: &Path) -> PathBuf {
      let path = dir.join("timetree.yaml");
      fs::write(
        &path,
        indoc! {r"
          n_skyline: 4
          coalescent_confidence: 3.5
        "},
      )
      .unwrap();
      path
    }

    #[test]
    fn test_config_timetree_file_overrides_defaults() {
      let dir = tempdir().unwrap();
      let path = write_config(dir.path());
      let args = parse_timetree(&["treetime", "timetree", "--config", path.to_str().unwrap()]);
      assert_eq!(
        (Some(4), Some(3.5), None),
        (args.n_skyline, args.coalescent_confidence, args.gen_per_year)
      );
    }

    #[test]
    fn test_config_timetree_cli_flag_overrides_file() {
      let dir = tempdir().unwrap();
      let path = write_config(dir.path());
      let args = parse_timetree(&[
        "treetime",
        "timetree",
        "--config",
        path.to_str().unwrap(),
        "--n-skyline",
        "8",
      ]);
      assert_eq!((Some(8), Some(3.5)), (args.n_skyline, args.coalescent_confidence));
    }

    #[test]
    fn test_config_keeps_the_command_line_only_settings_across_the_file() {
      let dir = tempdir().unwrap();
      let path = write_config(dir.path());
      let args = parse_timetree(&[
        "treetime",
        "timetree",
        "--config",
        path.to_str().unwrap(),
        "--dry-run",
        "-j",
        "3",
      ]);
      assert_eq!(
        (true, 3, Some(4)),
        (args.config_args.dry_run, args.jobs_args.jobs, args.n_skyline)
      );
    }

    #[test]
    fn test_config_timetree_absent_keeps_defaults() {
      let args = parse_timetree(&["treetime", "timetree"]);
      assert_eq!((None, None), (args.n_skyline, args.coalescent_confidence));
    }

    fn parse_ancestral(argv: &[&str]) -> TreetimeAncestralArgsRaw {
      let matches = TreetimeArgs::command().get_matches_from(argv);
      let sub = matches.subcommand_matches("ancestral").unwrap();
      let mut args = TreetimeAncestralArgsRaw::from_arg_matches(sub).unwrap();
      overlay_config(&mut args, sub, &BTreeSet::new()).unwrap();
      args
    }

    #[test]
    fn test_config_ancestral_config_satisfies_required_tree() {
      let dir = tempdir().unwrap();
      let path = dir.path().join("ancestral.yaml");
      fs::write(
        &path,
        indoc! {r"
        tree: from-config.nwk
        alignment: [a.fasta]
      "},
      )
      .unwrap();
      let args = parse_ancestral(&["treetime", "ancestral", "--config", path.to_str().unwrap()]);
      let tree = args.tree.tree.clone();
      TreetimeAncestralArgs::try_from(args).unwrap();
      assert_eq!(Some(dir.path().join("from-config.nwk")), tree);
    }

    #[test]
    fn test_config_relative_paths_in_the_file_resolve_from_its_folder_and_flags_from_the_working_directory() {
      let dir = tempdir().unwrap();
      let path = dir.path().join("timetree.yaml");
      fs::write(
        &path,
        indoc! {r"
          tree: tree.nwk
          alignment: [aln.fasta.xz, /data/other.fasta]
          output_all: out
        "},
      )
      .unwrap();
      let args = parse_timetree(&[
        "treetime",
        "timetree",
        "--config",
        path.to_str().unwrap(),
        "--metadata",
        "metadata.tsv",
      ]);
      assert_eq!(
        (
          Some(dir.path().join("tree.nwk")),
          vec![
            AlignmentItem::from_path(dir.path().join("aln.fasta.xz")),
            AlignmentItem::from_path("/data/other.fasta")
          ],
          Some(PathBuf::from("metadata.tsv")),
          Some(dir.path().join("out"))
        ),
        (
          args.tree.tree,
          args.alignment.alignment,
          args.metadata.metadata,
          args.output.output_all
        )
      );
    }

    #[test]
    fn test_config_runs_a_config_by_its_absolute_path_from_another_folder() {
      let dir = tempdir().unwrap();
      let zika = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/zika/20");
      fs::copy(zika.join("tree.nwk"), dir.path().join("tree.nwk")).unwrap();
      fs::copy(zika.join("aln.fasta.xz"), dir.path().join("aln.fasta.xz")).unwrap();
      let config = dir.path().join("ancestral.yaml");
      fs::write(&config, "tree: tree.nwk\nalignment: [aln.fasta.xz]\n").unwrap();
      let out = dir.path().join("out");
      let parsed = treetime_parse_cli_args(
        [
          "treetime",
          "ancestral",
          "--config",
          config.to_str().unwrap(),
          "--output-all",
          out.to_str().unwrap(),
        ],
        ColorChoice::Never,
      )
      .unwrap();
      let args = resolve_args(parsed).unwrap();
      run_command(args.command, &NoopProgress, &NoopProgress).unwrap();
      assert_eq!(true, out.join("ancestral.nwk").is_file());
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::file_value(           &[],                               Some(CoalescentArg::Opt))]
    #[case::v0_zero_clears_it(    &["--coalescent", "0"],            None)]
    #[case::v0_negative_zero(     &["--coalescent", "-0.0"],         None)]
    #[case::v0_negative_zero_joined(&["--coalescent=-0"],            None)]
    #[case::v0_zero_then_flag(    &["--coalescent=0.0", "--coalescent", "skyline"], Some(CoalescentArg::Skyline))]
    #[case::flag_overrides_it(    &["--coalescent", "skyline"],      Some(CoalescentArg::Skyline))]
    #[trace]
    fn test_config_v0_coalescent_zero_overrides_the_file(
      #[case] flags: &[&str],
      #[case] expected: Option<CoalescentArg>,
    ) {
      let dir = tempdir().unwrap();
      let path = dir.path().join("timetree.yaml");
      fs::write(&path, "coalescent: opt\n").unwrap();
      let argv = ["treetime", "timetree", "--config", path.to_str().unwrap()]
        .into_iter()
        .chain(flags.iter().copied());
      let parsed = treetime_parse_cli_args(argv, ColorChoice::Never).unwrap();
      let TreetimeCommands::Timetree(args) = resolve_args(parsed).unwrap().command else {
        panic!("expected the timetree command");
      };
      assert_eq!(expected, args.coalescent);
    }

    #[test]
    fn test_config_ancestral_accepts_schema_key() {
      let dir = tempdir().unwrap();
      let path = dir.path().join("ancestral.yaml");
      fs::write(
        &path,
        indoc! {r#"
          "$schema": "https://raw.githubusercontent.com/neherlab/treetime/rust/packages/schemas/input-config-ancestral.schema.json"
          tree: from-config.nwk
          alignment: [a.fasta]
        "#},
      )
      .unwrap();
      let args = parse_ancestral(&["treetime", "ancestral", "--config", path.to_str().unwrap()]);
      assert_eq!(Some(dir.path().join("from-config.nwk")), args.tree.tree);
    }

    #[test]
    fn test_config_ancestral_missing_tree_everywhere_errors() {
      let result = TreetimeAncestralArgs::try_from(parse_ancestral(&["treetime", "ancestral"]));
      assert_error!(
        result,
        "the following required arguments were not provided:\n  --tree <FILE>\n\n  tip: to build the tree from the alignment, add --build-tree"
      );
    }

    mod reject_unknown_key {
      use super::*;

      #[test]
      fn test_config_ancestral_rejects_unknown_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(&path, "definitely_not_a_real_field: 1\n").unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "ancestral", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("ancestral").unwrap();
        let mut args = TreetimeAncestralArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(
          result,
          "invalid configuration: unknown field `definitely_not_a_real_field`"
        );
      }

      #[test]
      fn test_config_clock_rejects_unknown_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(&path, "definitely_not_a_real_field: 1\n").unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "clock", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("clock").unwrap();
        let mut args = TreetimeClockArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(
          result,
          "invalid configuration: unknown field `definitely_not_a_real_field`"
        );
      }

      #[test]
      fn test_config_timetree_rejects_unknown_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(&path, "definitely_not_a_real_field: 1\n").unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "timetree", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("timetree").unwrap();
        let mut args = TreetimeTimetreeArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(
          result,
          "invalid configuration: unknown field `definitely_not_a_real_field`"
        );
      }

      #[test]
      fn test_config_optimize_rejects_unknown_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(&path, "definitely_not_a_real_field: 1\n").unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "optimize", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("optimize").unwrap();
        let mut args = TreetimeOptimizeArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(
          result,
          "invalid configuration: unknown field `definitely_not_a_real_field`"
        );
      }

      #[test]
      fn test_config_prune_rejects_unknown_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(&path, "definitely_not_a_real_field: 1\n").unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "prune", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("prune").unwrap();
        let mut args = TreetimePruneArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(
          result,
          "invalid configuration: unknown field `definitely_not_a_real_field`"
        );
      }

      #[test]
      fn test_config_mugration_rejects_unknown_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(&path, "definitely_not_a_real_field: 1\n").unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "mugration", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("mugration").unwrap();
        let mut args = TreetimeMugrationArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(
          result,
          "invalid configuration: unknown field `definitely_not_a_real_field`"
        );
      }

      #[test]
      fn test_config_homoplasy_rejects_unknown_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(&path, "definitely_not_a_real_field: 1\n").unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "homoplasy", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("homoplasy").unwrap();
        let mut args = TreetimeHomoplasyArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(
          result,
          "invalid configuration: unknown field `definitely_not_a_real_field`"
        );
      }

      #[test]
      fn test_config_ancestral_rejects_unknown_nested_key() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("config.yaml");
        fs::write(
          &path,
          indoc! {r"
          model_args:
            not_a_model_field: 1
        "},
        )
        .unwrap();
        let matches =
          TreetimeArgs::command().get_matches_from(["treetime", "ancestral", "--config", path.to_str().unwrap()]);
        let sub = matches.subcommand_matches("ancestral").unwrap();
        let mut args = TreetimeAncestralArgsRaw::from_arg_matches(sub).unwrap();
        let result = overlay_config(&mut args, sub, &BTreeSet::new());
        assert_error!(result, "invalid configuration: unknown field `model_args`");
      }
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::both_in_the_file(    (None,                "keep_root: true\nreroot: oldest\n"),  Some(0))]
    #[case::one_on_command_line( (Some("--keep-root"), "reroot: oldest\n"),                   Some(0))]
    #[case::overrides_file_value((Some("--keep-root"), "keep_root: false\nreroot: oldest\n"), Some(17))]
    #[trace]
    fn test_config_clock_rejects_keep_root_with_reroot(
      #[case] (flag, text): (Option<&str>, &str),
      #[case] keep_root_offset: Option<usize>,
    ) {
      let dir = tempdir().unwrap();
      let path = dir.path().join("clock.yaml");
      fs::write(&path, text).unwrap();
      let argv = ["treetime", "clock", "--config", path.to_str().unwrap()]
        .into_iter()
        .chain(flag);
      let matches = TreetimeArgs::command().get_matches_from(argv);
      let sub = matches.subcommand_matches("clock").unwrap();
      let mut args = TreetimeClockArgsRaw::from_arg_matches(sub).unwrap();
      let report = overlay_config(&mut args, sub, &BTreeSet::new()).err().unwrap();
      assert_eq!(
        (
          o!("invalid configuration: `keep_root` cannot be used together with `reroot`"),
          vec![keep_root_offset]
        ),
        (
          report_to_string(&report),
          InvalidConfig::problems_of(&report)
            .iter()
            .map(|problem| problem.span.map(|span| span.offset))
            .collect::<Vec<_>>()
        )
      );
    }

    #[test]
    fn test_config_timetree_reads_json_document() {
      let dir = tempdir().unwrap();
      let path = dir.path().join("config.json");
      fs::write(&path, r#"{ "n_skyline": 4 }"#).unwrap();
      let args = parse_timetree(&["treetime", "timetree", "--config", path.to_str().unwrap()]);
      assert_eq!(Some(4), args.n_skyline);
    }

    #[test]
    fn test_config_timetree_preserves_scientific_notation_precision() {
      let dir = tempdir().unwrap();
      let path = dir.path().join("config.yaml");
      fs::write(&path, "clock_rate: 5.7e-05\n").unwrap();
      let args = parse_timetree(&["treetime", "timetree", "--config", path.to_str().unwrap()]);
      pretty_assert_ulps_eq!(5.7e-05, args.clock_rate.unwrap());
    }
  }

  mod required_args {
    use app_commands::commands::ancestral::args::{TreetimeAncestralArgs, TreetimeAncestralArgsRaw};
    use app_commands::commands::clock::args::{TreetimeClockArgs, TreetimeClockArgsRaw};
    use app_commands::commands::homoplasy::args::{TreetimeHomoplasyArgs, TreetimeHomoplasyArgsRaw};
    use app_commands::commands::mugration::args::{TreetimeMugrationArgs, TreetimeMugrationArgsRaw};
    use app_commands::commands::optimize::args::{TreetimeOptimizeArgs, TreetimeOptimizeArgsRaw};
    use app_commands::commands::prune::args::{TreetimePruneArgs, TreetimePruneArgsRaw};
    use app_commands::commands::shared::alignment::AlignmentArgs;
    use app_commands::commands::shared::metadata::MetadataArgs;
    use app_commands::commands::shared::tree_input::TreeArgs;
    use app_commands::commands::timetree::args::{TreetimeTimetreeArgs, TreetimeTimetreeArgsRaw};
    use treetime_utils::assert_error;

    #[test]
    fn test_config_required_ancestral_missing_tree_errors() {
      assert_error!(
        TreetimeAncestralArgs::try_from(TreetimeAncestralArgsRaw::default()),
        "the following required arguments were not provided:\n  --tree <FILE>\n\n  tip: to build the tree from the alignment, add --build-tree"
      );
    }

    #[test]
    fn test_config_required_optimize_missing_tree_errors() {
      assert_error!(
        TreetimeOptimizeArgs::try_from(TreetimeOptimizeArgsRaw::default()),
        "the following required arguments were not provided:\n  --tree <FILE>\n\n  tip: to build the tree from the alignment, add --build-tree"
      );
    }

    #[test]
    fn test_config_required_prune_missing_tree_errors() {
      assert_error!(
        TreetimePruneArgs::try_from(TreetimePruneArgsRaw::default()),
        "the following required arguments were not provided:\n  --tree <FILE>"
      );
    }

    #[test]
    fn test_config_required_clock_missing_tree_and_metadata_lists_both() {
      assert_error!(
        TreetimeClockArgs::try_from(TreetimeClockArgsRaw::default()),
        "the following required arguments were not provided:\n  --tree <FILE>\n  --metadata <FILE>\n\n  tip: to build a tree from an alignment, run 'treetime build' and give its tree with --tree"
      );
    }

    #[test]
    fn test_config_required_clock_missing_metadata_errors() {
      let raw = TreetimeClockArgsRaw {
        tree: TreeArgs {
          tree: Some("tree.nwk".into()),
        },
        ..Default::default()
      };
      assert_error!(
        TreetimeClockArgs::try_from(raw),
        "the following required arguments were not provided:\n  --metadata <FILE>"
      );
    }

    #[test]
    fn test_config_required_mugration_missing_all_lists_all() {
      assert_error!(
        TreetimeMugrationArgs::try_from(TreetimeMugrationArgsRaw::default()),
        "the following required arguments were not provided:\n  --tree <FILE>\n  --metadata <FILE>\n  --attribute <COLUMN>"
      );
    }

    #[test]
    fn test_config_required_mugration_only_attribute_missing_lists_attribute() {
      let raw = TreetimeMugrationArgsRaw {
        tree: TreeArgs {
          tree: Some("tree.nwk".into()),
        },
        metadata: MetadataArgs {
          metadata: Some("metadata.tsv".into()),
        },
        ..Default::default()
      };
      assert_error!(
        TreetimeMugrationArgs::try_from(raw),
        "the following required arguments were not provided:\n  --attribute <COLUMN>"
      );
    }

    #[test]
    fn test_config_required_mugration_only_metadata_missing_lists_metadata() {
      let raw = TreetimeMugrationArgsRaw {
        tree: TreeArgs {
          tree: Some("tree.nwk".into()),
        },
        attribute: Some("country".to_owned()),
        ..Default::default()
      };
      assert_error!(
        TreetimeMugrationArgs::try_from(raw),
        "the following required arguments were not provided:\n  --metadata <FILE>"
      );
    }

    #[test]
    fn test_config_required_homoplasy_missing_tree_errors() {
      assert_error!(
        TreetimeHomoplasyArgs::try_from(TreetimeHomoplasyArgsRaw::default()),
        "the following required arguments were not provided:\n  --tree <FILE>\n\n  tip: to build the tree from the alignment, add --build-tree"
      );
    }

    #[test]
    fn test_config_required_timetree_missing_tree_and_metadata_lists_both() {
      assert_error!(
        TreetimeTimetreeArgs::try_from(TreetimeTimetreeArgsRaw::default()),
        "the following required arguments were not provided:\n  --tree <FILE>\n  --metadata <FILE>\n\n  tip: to build the tree from the alignment, add --build-tree"
      );
    }

    #[test]
    fn test_config_required_timetree_with_tree_metadata_and_alignment_ok() {
      let raw = TreetimeTimetreeArgsRaw {
        tree: TreeArgs {
          tree: Some("tree.nwk".into()),
        },
        metadata: MetadataArgs {
          metadata: Some("metadata.tsv".into()),
        },
        alignment: AlignmentArgs {
          alignment: vec!["aln.fasta".into()],
        },
        ..Default::default()
      };
      TreetimeTimetreeArgs::try_from(raw).unwrap();
    }
  }

  mod round_trip {
    use app_commands::commands::ancestral::args::TreetimeAncestralArgsRaw;
    use app_commands::commands::clock::args::TreetimeClockArgsRaw;
    use app_commands::commands::homoplasy::args::TreetimeHomoplasyArgsRaw;
    use app_commands::commands::mugration::args::TreetimeMugrationArgsRaw;
    use app_commands::commands::optimize::args::TreetimeOptimizeArgsRaw;
    use app_commands::commands::prune::args::TreetimePruneArgsRaw;
    use app_commands::commands::timetree::args::TreetimeTimetreeArgsRaw;
    use pretty_assertions::assert_eq;
    use treetime_utils::io::json::{from_json_value, to_json_value};

    #[test]
    fn test_config_round_trip_ancestral() {
      let value = to_json_value(&TreetimeAncestralArgsRaw::default()).unwrap();
      let back: TreetimeAncestralArgsRaw = from_json_value(&value).unwrap();
      assert_eq!(value, to_json_value(&back).unwrap());
    }

    #[test]
    fn test_config_round_trip_clock() {
      let value = to_json_value(&TreetimeClockArgsRaw::default()).unwrap();
      let back: TreetimeClockArgsRaw = from_json_value(&value).unwrap();
      assert_eq!(value, to_json_value(&back).unwrap());
    }

    #[test]
    fn test_config_round_trip_homoplasy() {
      let value = to_json_value(&TreetimeHomoplasyArgsRaw::default()).unwrap();
      let back: TreetimeHomoplasyArgsRaw = from_json_value(&value).unwrap();
      assert_eq!(value, to_json_value(&back).unwrap());
    }

    #[test]
    fn test_config_round_trip_mugration() {
      let value = to_json_value(&TreetimeMugrationArgsRaw::default()).unwrap();
      let back: TreetimeMugrationArgsRaw = from_json_value(&value).unwrap();
      assert_eq!(value, to_json_value(&back).unwrap());
    }

    #[test]
    fn test_config_round_trip_optimize() {
      let value = to_json_value(&TreetimeOptimizeArgsRaw::default()).unwrap();
      let back: TreetimeOptimizeArgsRaw = from_json_value(&value).unwrap();
      assert_eq!(value, to_json_value(&back).unwrap());
    }

    #[test]
    fn test_config_round_trip_prune() {
      let value = to_json_value(&TreetimePruneArgsRaw::default()).unwrap();
      let back: TreetimePruneArgsRaw = from_json_value(&value).unwrap();
      assert_eq!(value, to_json_value(&back).unwrap());
    }

    #[test]
    fn test_config_round_trip_timetree() {
      let value = to_json_value(&TreetimeTimetreeArgsRaw::default()).unwrap();
      let back: TreetimeTimetreeArgsRaw = from_json_value(&value).unwrap();
      assert_eq!(value, to_json_value(&back).unwrap());
    }
  }
}
