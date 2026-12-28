# wasm-bindgen of the debug threaded WebAssembly module needs more than 14 GB

The link of the threaded WebAssembly module in the `dev` profile runs out of memory under the memory limits that agents and CI jobs usually get. `emcc` runs the `wasm-bindgen` CLI on the linked module with `--keep-lld-exports --keep-debug`, and that process alone needs more than 14 GB. The kernel stopped it twice on Mon 28 Dec 2026:

- `just test-wasm-mt` in a container limited to 14 GiB: `Memory cgroup out of memory: Killed process (wasm-bindgen) total-vm:15504260kB, anon-rss:14348076kB`, and `emcc: error: '.../wasm-bindgen .../app_wasm.wasm --keep-lld-exports --keep-debug --out-dir ...' failed (received SIGKILL (-9))`
- the group `wasm-types` of `just gen`, which builds the same module, in a container limited to 10 GB

The same `just test-wasm-mt` passed in a container limited to 24 GiB. So `just test-wasm-mt` and `just gen wasm-types` fail on a build host share of 14 GB or less, and the failure reads as a link error of `app-wasm` instead of a memory limit.

The recipe `_compile-wasm-mt` builds the module with the profile of the mode ([justfile#L823-L824](../../justfile#L823-L824)); `test-wasm-mt` uses `dev` ([justfile#L346](../../justfile#L346)). The `dev` profile keeps the default full debug information, so rustc passes `-g` to `emcc`, and `emcc` passes `--keep-debug` to `wasm-bindgen`. The single-threaded module of `just test-wasm` links in the same profile within 14 GB.

> [!IMPORTANT]
> **Investigation required.** Which input makes the memory grow: the DWARF that `--keep-debug` keeps, the size of the threaded module (std rebuilt with atomics, the OpenMP runtime, the threaded archives of the tree-building libraries), or both. Evidence to collect: the peak memory of `wasm-bindgen` for the threaded `dev` module, the same module with `debug = "line-tables-only"`, and the single-threaded `dev` module.

## Fix direction

Reduce the debug information of the threaded WebAssembly build until its link fits in a usual share, for example line tables only in the `dev` mode of `_compile-wasm-mt`, if the investigation shows that the DWARF is the cause. Otherwise, state the memory that the two recipes need in their descriptions and in the developer guide, so that a worker asks for that memory before it starts them.

## Validation

`just test-wasm-mt` and `just gen wasm-types` pass in a container limited to 14 GB, or their descriptions state the memory they need and the developer guide repeats it.
