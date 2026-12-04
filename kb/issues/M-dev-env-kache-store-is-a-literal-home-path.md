# `KACHE_STORE` in `.env` holds a literal home path, so a `.env` from another machine fails

## Summary

The project rules set `KACHE_STORE` to `$HOME/.kache/treetime`, in the checkout's `.env` or in the environment. The `.env` loader does not expand `~` or `$HOME`, so `.env` must hold an absolute path that names the home folder of one machine. When the same `.env` is used on a machine with another home folder, for example after a copy into another checkout or worktree, the path does not exist there and may not be creatable. Every `dev/docker/run` command then stops before the container starts:

```
mkdir: cannot create directory '<home>/.kache': Permission denied
```

## Cause

- `load_env_file()` in `dev/lib/env.sh` takes the value as written: it expands neither `~` nor `$HOME`
- `dev/docker/run` runs `mkdir -p "${KACHE_STORE}"` before it mounts the store, and the script stops on the error (`set -e`)
- The justfile reads the same variable through `set dotenv-load` (`kache_store` in `justfile`)
- No default exists: without `KACHE_STORE`, builds run without the cache

## Fix direction

Make the default independent of the machine: when `KACHE_STORE` is not set, use `$HOME/.kache/treetime` in `dev/docker/run` and in the justfile, and describe the `.env.example` line as an optional override. A `.env` then needs the variable only to choose another store. Alternatively, expand a leading `~` or `$HOME` in `load_env_file()`; the justfile's dotenv loader must then give the same value, which is not checked.

## Validation

- A checkout whose `.env` has no `KACHE_STORE` builds with the kache store under the current `HOME`
- `dev/docker/run just fmt-rs` runs with the same `.env` for two users with different home folders
