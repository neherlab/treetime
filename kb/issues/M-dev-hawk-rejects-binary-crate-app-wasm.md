# `just hawk` stops on the binary crate `app-wasm`

## Summary

`just hawk` stops before any check with `unknown --exclude-crate value(s): app_wasm`, so the check of unnecessary public items (cargo-hawk) does not run.

## Cause

The recipe passes every crate of the `public_api_crates` variable of the `justfile` as `--exclude-crate=<crate>`. The list includes `app_wasm`, but `app-wasm` is a binary crate: it has only `packages/app-wasm/src/main.rs` and no library target. `cargo hawk --exclude-crate` accepts only library crates and rejects the whole command line for an unknown value.

The recipe `dylint` passes the same list to `pub-unused-report` as `--exclude-crate`. That program accepts every name and needs the entry: `fn unused_defs()` in `dev/lints/dylint-custom/src/bin/pub-unused-report.rs` counts a public item of an executable as used only when its own crate uses it, so without the entry it can report the `#[wasm_bindgen]` items that only JavaScript calls.

## Resolution

- Pass `app_wasm` only to `pub-unused-report`, and the library crates of the list to both tools. Run `just hawk` and `just dylint` to check both
