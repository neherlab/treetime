# An output that is a hard link of an input overwrites the input

The input check compares the file that each path opens: the existing prefix is canonicalized, then `.` and `..` apply (`fn opened_path`, used by `fn reject_overwritten_inputs` in [packages/app-commands/src/commands/shared/run_paths.rs](../../packages/app-commands/src/commands/shared/run_paths.rs)). Two hard links of one file keep different canonical paths. With `--tree tree.nwk` and `--output-clock-model result.json`, where `result.json` is a second hard link of `tree.nwk`, the check passes, the run reads the tree, and `File::create` then truncates the same file and writes JSON into it.

## Fix direction

Compare existing files by file identity (device and inode on Unix, volume serial and file index on Windows) in addition to `fn opened_path`, which stays the key for files that do not exist yet. The `same-file` crate (already in `Cargo.lock` through `walkdir`) provides `Handle` and `is_same_file` for both platforms; adding it as a direct dependency needs the steps of "Adding a dependency" and a new `just kache-input-audit` record. The symbolic-link case in `test_run_paths.rs` gets a hard-link row.
