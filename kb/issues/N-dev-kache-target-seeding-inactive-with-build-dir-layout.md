# kache tracks no target folder of the project's builds

## Summary

kache keeps a list of the target folders that its builds write (`kache targets`). Three of its features work from that list: target seeding, which copies the dependency units of another checkout into a new target folder; the cleanup of target folders; and, since kache 2.5, the eviction order of a full store, which first evicts the entries of dependency versions that no `Cargo.lock` of a tracked checkout lists. With kache 2.5.1 and the settings of `.config/kache.toml`, the list stays empty for every build of this project, so none of the three features applies. Builds stay correct: seeding and cleanup are off on purpose, and a full store evicts by its usual score of idle time, hits, and size.

## Cause

kache records a target folder only from a compile of a workspace crate that goes through the cache (`remember_target_root_built_by()` in kache `src/wrapper.rs`), or from incremental seeding, which `.config/kache.toml` turns off.

- Dev, test, release, and clippy builds: `preserve_incremental = true` passes the workspace crates, which keep their incremental state, to rustc before that step, so no compile records the target folder
- Dist and cross builds: their workspace crates go through the cache, and `kache targets` still lists no folder after a cross build

> [!IMPORTANT]
> **Investigation required.** Find why a cross build records no target folder: run `dev/cross/build treetime` with `KACHE_LOG=debug` and look for the registration of `.build/cross/<target>/kache`, the workspace root that kache derives (`path_normalization_root()` in kache `src/args.rs`), and the checks of `target_root_is_safe()` in kache `crates/kache-store/src/filesystem.rs`

kache 0.28 also recorded targets under `.build/` with the registry source of a dependency as their workspace. kache 2.5 no longer records a registry source as the workspace of a target (`owns_its_target()` in kache `src/wrapper.rs`).

## Evidence

- kache 2.5.1, Thu 10 Dec 2026: after build, test, and lint runs in a clone and a worktree of it on a build host, in the container and on the host, and after cross builds for `x86_64-unknown-linux-gnu`, `kache targets` printed "No tracked target directories" for each store. The same holds for container and host builds on a workstation
- kache 0.28.1, earlier trial: `kache targets` showed two test targets recorded under the registry source of `tikv-jemalloc-sys`

## Resolution options

- Ask kache upstream to record the target folder of a build whose workspace crates keep their incremental state, for example from the first dependency compile of a build, and to accept a target folder of a custom profile
- Turning `preserve_incremental` off would record the targets of dev builds, but every edit would then rebuild the workspace crates without incremental state
