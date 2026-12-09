# Dependency code that runs during the build reads inputs that kache cannot see

## Summary

kache reuses the result of a compile or a build script when the inputs that cargo declares are unchanged. A proc macro or a build script that reads a file or an environment variable without declaring it (`cargo:rerun-if-changed`, `cargo:rerun-if-env-changed`) then gets a stale result after that input changes, also after `cargo clean`, because the result stays in the store. Trials with kache 0.28.1 and 2.4.0 reproduced such stale results, also for a git dependency.

`dev/kache-input-audit` (`just kache-input-audit`) lists such reads in the code that runs during the build: build scripts, proc macros, and the libraries that they use, in the workspace and in the dependencies of `Cargo.lock`. The workspace crates have no finding. Every dependency finding is in `dev/kache-input-audit.toml` with its review. None changes the output of a build of this project today; one can after a tool update.

## Findings that can affect output

- `prost-build`, used by the build script of `util-usher-mat`, reads `PROTOC` and `PROTOC_INCLUDE` without declaring them. Nothing sets them; prost-build runs `protoc` from `PATH` at the version of `.config/mise.lock`. In the images, `protoc` is always `/usr/local/bin/protoc`, so kache cannot see a protoc update in the inputs of the build script. The kache key salt (`KACHE_KEY_SALT`, a digest of the tool pins and the Cargo and kache configuration) changes with `.config/mise.lock`, so the update gives every compile a new key. In an existing target folder, Cargo itself does not rerun the build script after a protoc update, with or without kache. The `.proto` files themselves are declared
- `document-features`, through `crossterm`, reads the `Cargo.toml` of the invoking crate to write feature docs; this changes only rustdoc text, and the invoking crate is a registry crate whose files never change

The other findings read variables that nothing in this project sets (debug and test switches such as `STRUM_DEBUG` or `ZEROCOPY_BLESS`), variables that cargo sets for each unit under a computed name, files that the generated code includes with `include_str!`, or run only on Windows hosts.

## Limits of the audit

The scan matches source text: it reports reads that never run (unused code paths, inline test modules), and it misses reads through macros or helper functions that the patterns do not name. A finding is a lead for a review, and a dependency without findings is not proven clean.

## Fix direction

- Declare `cargo:rerun-if-env-changed=PROTOC` and `PROTOC_INCLUDE` in the build script of `util-usher-mat`, and give the protoc version to the build script as an input, so Cargo reruns it after a protoc update
- Report undeclared reads upstream for the dependencies whose reads can change output
