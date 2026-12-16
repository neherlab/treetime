# The CI checks fail on `rust`

`.github/workflows/cli.yml` fails on the pushes to `rust`. Of the runs from Thu 19 Nov 2026 to Tue 15 Dec 2026, only the run of `ce76a51` (Sun 6 Dec 2026) passed. In the [run of `d816529`](https://github.com/neherlab/treetime/actions/runs/49604866980) two check groups fail:

- **Format and config lints**: `cargo shear` reports the unused dependency `maplit` of `packages/treetime-io/Cargo.toml`, which no source of the crate uses
- **Custom lints**: the dylint library reports warnings in `treetime`, `app-commands`, `treetime-phylo-sys` (its build script and library), `app-backend`, `treetime-io`, and `app-wasm`. Most are `items are not ordered callers-before-callees`; others are `debug remnant: println!` in the build script of `treetime-phylo-sys`, whose `println!` lines are the directives that Cargo reads, discarded errors (`.ok()`, `if let Ok(..)`), catch-all match arms, and new mordant findings

A red gate on `rust` hides new failures: every push fails the same way, whether it adds a finding or not.

## Fix

- Remove `maplit` from `packages/treetime-io/Cargo.toml`
- Resolve each dylint finding, or exempt the Cargo directives of build scripts in `[debug_remnants]` of `dylint.toml` if the lint does not recognize them
- `just check-group <group>` reproduces each group; `dylint` is a slow recipe and runs only on request
