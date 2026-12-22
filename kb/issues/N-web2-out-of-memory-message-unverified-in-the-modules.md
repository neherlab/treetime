# Out-of-memory message of web2 not verified on a real allocation failure

The browser back end (`packages/app-wasm/src/jobs.rs`) ends a run with the out-of-memory message ("TreeTime ran out of browser memory while allocating 4.2 GB. The TreeTime CLI and the desktop app have no browser memory limit.", without the size when it is not known) in two cases: a crashed run worker whose error lines hold Rust's `memory allocation of <n> bytes failed`, and a run whose error has the kind `out-of-memory`, which a tree-building library sets when it returns its `out_of_memory` status. The original lines and messages stay as causes. No run has shown that a real allocation failure produces Rust's line in the run worker.

> [!IMPORTANT]
> **Investigation required.** Run a build whose memory need exceeds 4 GiB (for example `native-nj` on a synthetic alignment whose n-by-n distance matrix passes 4 GiB) in the single-threaded and in the threaded module, and check that the run ends with the message, and that a following run starts. In the threaded module the command runs on a pthread. [kb/decisions/app-web2-wasm-worker-back-end.md](../decisions/app-web2-wasm-worker-back-end.md) states that Emscripten forwards the stderr of every thread to the run worker's `printErr`, but no run has shown it for an allocation failure; if the line does not arrive, `app-wasm` needs a global allocator that records a failed request where the run worker can read it, as nextclade-web's `alloc_report.rs` does.

## Other forms of the failure

The run worker matches only Rust's line `memory allocation of <n> bytes failed`. An allocation failure in C++ code of a library can end as an Emscripten abort (`Aborted(OOM)`), a `RangeError` of `WebAssembly.Memory.grow()`, or an uncaught `std::bad_alloc`, which the match misses; the run then ends with the raw line. The investigation above should trigger each form.
