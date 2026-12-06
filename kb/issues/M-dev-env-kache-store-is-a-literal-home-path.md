# `KACHE_STORE` in `.env` holds a literal home path, so a `.env` from another machine fails

## Summary

`KACHE_STORE` optionally moves the kache stores out of the cache root, in the checkout's `.env` or in the environment, for example to `$HOME/.kache/treetime`. The `.env` loader does not expand `~` or `$HOME`, so `.env` must hold an absolute path that names the home folder of one machine. When the same `.env` is used on a machine with another home folder, for example after a copy into another checkout or worktree, the path does not exist there and may not be creatable. Every `dev/docker/run` command then stops before the container starts:

```
mkdir: cannot create directory '<home>/.kache': Permission denied
```

## Cause

- `load_env_file()` in `dev/lib/env.sh` takes the value as written: it expands neither `~` nor `$HOME`
- `dev/cache-env` runs `mkdir -p` on the kache folder under `KACHE_STORE`, and `dev/docker/run` stops on the error (`set -e`)
- Without `KACHE_STORE`, the kache stores stay in the cache root (`.cache/` of the main checkout), so only a `.env` that sets the variable is affected

## Fix direction

Expand a leading `~` or `$HOME` in `load_env_file()`, or accept only paths that exist on the machine and name the `.env` line in the error.

## Validation

- `dev/docker/run just fmt-rs` runs with the same `.env` for two users with different home folders
