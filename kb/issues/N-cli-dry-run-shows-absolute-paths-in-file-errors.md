# The dry run shows absolute paths in errors that name a file, while the run shows the path as given

`--dry-run` resolves every input path of the settings against the folder of the config file, or the working folder, before it reports (`fn dry_run_text()` in `packages/app-cli/src/cli/dry_run.rs` calls `fn resolve_config_paths()` before `fn partition_preview_lines()` in `packages/app-commands/src/commands/shared/partition_preview.rs`). An error that names a file, such as an annotation that the partition rules reject, therefore shows the absolute path in the dry run, while the run of the same settings shows the path as the user wrote it. The CDS listing of the dry run shows the absolute path of each annotation for the same reason.

A user who compares the dry run with the run sees two different paths for one file, and a path in a dry-run message does not match the text of the config file.

## Fix direction

Report each file with the path as written in the settings, in the dry run and in the run, and resolve the path only to read the file.

## Validation

- A config with `annotation: annotation.gff3` whose annotation the rules reject gives the same file path in the error of `--dry-run` and of the run
