# The dry run shows absolute paths in errors that name a file, while the run shows the path as given

The run and the dry run both resolve the input paths of a config file against the absolute folder of the config file when they load it (`fn load_config_document()` in `packages/app-commands/src/config/load.rs`, with the folder from `fn config_folder()` in `packages/app-cli/src/cli/config.rs`), so a path from a config file shows as an absolute path in both modes.

`--dry-run` also resolves the paths given on the command line, and the command-line values that override the config file, against the working folder before it reports (`fn dry_run_text()` in `packages/app-cli/src/cli/dry_run.rs` calls `fn resolve_config_paths()` on all settings before `fn partition_preview_lines()` in `packages/app-commands/src/commands/shared/partition_preview.rs`). An error that names such a file, such as an annotation that the partition rules reject, therefore shows the absolute path in the dry run, while the run of the same settings shows the path as the user wrote it. The CDS listing of the dry run shows the absolute path of each such annotation for the same reason.

A user who compares the dry run with the run sees two different paths for one file given on the command line, and a path in an error message does not match the text of the config file in either mode.

## Fix direction

Report each file with the path as written in the settings, in the dry run and in the run, and resolve the path only to read the file.

## Validation

- A run with `--annotation annotation.gff3` on the command line, whose annotation the rules reject, gives the same file path in the error of `--dry-run` and of the run
- A config with `annotation: annotation.gff3` whose annotation the rules reject gives the path as written in the config file, in both modes
