# Profiling can sample a binary from another build

`dev/profile` builds with `just build-profiling`, then runs `.build/container/cargo/profiling/<program>`. With audited kache active, the `justfile` sets `CARGO_TARGET_DIR` to `.build/container/cargo/kache`. The launcher either reports a missing binary or runs the older plain binary. The heap commands in `docs/en/development/performance.md` also assume the plain path.

## Resolution and verification

Have the build supply the exact executable path. Check both modes, including a stale executable in the other directory and a requested cache that falls back to plain compilation.
