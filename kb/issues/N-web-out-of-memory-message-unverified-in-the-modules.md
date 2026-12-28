# The error of an out-of-memory run is not verified on a real allocation failure

A run worker whose module aborts ends its run with the error lines of the module: the last 20 lines of stderr, then the abort reason (`class ErrorLines` in `packages/app-web/src/workers/instantiate.ts`, `class ModuleHost` in `packages/app-web/src/workers/moduleHost.ts`). Rust writes `memory allocation of <n> bytes failed` to stderr when an allocation fails, so the run error should name the failed allocation. No run has shown that a real allocation failure produces this line in the run worker.

> [!IMPORTANT]
> **Investigation required.** Run a build whose memory need exceeds 4 GiB (for example `native-nj` on a synthetic alignment whose n-by-n distance matrix passes 4 GiB) in the single-threaded and in the threaded module, and check that the run error names the failed allocation, and that a following run starts. In the threaded module the command runs on a pthread. Emscripten forwards the stderr of every thread to the `printErr` of the run worker, but no run has shown it for an allocation failure; if the line does not arrive, `app-wasm` needs a global allocator that records a failed request where the run worker can read it, as nextclade-web's `alloc_report.rs` does.

## Other forms of the failure

An allocation failure in C++ code of a library can end as an Emscripten abort (`Aborted(OOM)`), a `RangeError` of `WebAssembly.Memory.grow()`, or an uncaught `std::bad_alloc`. The run then ends with the raw line, which does not say that the browser memory limit of 4 GiB was reached. The investigation above should trigger each form.
