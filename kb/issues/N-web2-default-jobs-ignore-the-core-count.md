# The web app runs with 8 threads regardless of the device

Without a `jobs` URL parameter, every web run uses 8 threads (`DEFAULT_JOBS` in `packages/app-web2/src/backend/threads.ts`), whatever the number of cores of the device; `navigator.hardwareConcurrency` is not read. The threaded module then starts 17 web workers ([N-web2-thread-pool-started-for-every-job.md](N-web2-thread-pool-started-for-every-job.md)), and on a device with 2 or 4 cores more threads than cores compete for them. The OpenMP threads of the tree-building libraries do not, because `fn max_threads()` in `packages/treetime-phylo-sys/src/call.rs` limits them to the processor count that the runtime reports.

> [!IMPORTANT]
> **Investigation required.** The cost of 8 threads on a device with fewer cores is not measured. Measure a `sc2/5100` timetree run on a device, or with a CPU limit, of 2 and 4 cores with `?jobs=8` and with `jobs` equal to the core count.

## Fix direction

Default the job count to `navigator.hardwareConcurrency`, bounded above by 8, and keep the `jobs` URL parameter as the override. [kb/decisions/app-web2-wasm-worker-back-end.md](../decisions/app-web2-wasm-worker-back-end.md) records the default of 8, so the change needs the approval of the user and an update of that file.
