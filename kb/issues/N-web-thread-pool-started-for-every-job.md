# The threaded web module starts the library thread pool for every run

The threaded WebAssembly module links with `-sPTHREAD_POOL_SIZE=2*globalThis.treetimeJobs+1` (`dev/cargo/wasm-mt.toml`), and each run has its own instance of the module, so each run starts 17 web workers at the default of 8 threads before it computes. The pool has one more worker than twice the job count, because the OpenMP threads of the tree-building libraries need their own workers. Runs that build no tree with a library pay for the same pool.

> [!IMPORTANT]
> **Investigation required.** Measure the start time and the memory of the threaded module with a pool of `jobs + 1` and of `2 * jobs + 1`, and check whether Emscripten can start the OpenMP threads on demand from a worker without a stall.

## Fix direction

Size the pool by the run: the larger pool only for runs that call a library method.
