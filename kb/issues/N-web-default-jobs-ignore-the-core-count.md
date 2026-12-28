# The web app runs with 8 threads regardless of the device

Without a `jobs` URL parameter, every web run uses 8 threads (`DEFAULT_JOBS` in `packages/app-web/src/workers/threads.ts`), whatever the number of cores of the device; `navigator.hardwareConcurrency` is not read. The threaded module then starts 17 web workers ([N-web-thread-pool-started-for-every-job.md](N-web-thread-pool-started-for-every-job.md)), and on a device with 2 or 4 cores more threads than cores compete for them. The OpenMP threads of the tree-building libraries do not, because `fn max_threads()` in `packages/treetime-phylo-sys/src/call.rs` limits them to the processor count that the runtime reports.

> [!IMPORTANT]
> **Investigation required.** The cost of 8 threads on a device with fewer cores is not measured. Measure a `sc2/5100` timetree run on a device, or with a CPU limit, of 2 and 4 cores with `?jobs=8` and with `jobs` equal to the core count.

## Fix direction

Default the job count to `navigator.hardwareConcurrency`, at most 8, and keep the `jobs` URL parameter as the override. The bound applies only to the default: the `jobs` URL parameter has no upper limit (decided by the user, Mon 28 Dec 2026). [kb/decisions/web-app-webassembly-workers.md](../decisions/web-app-webassembly-workers.md) records the default of 8, so the change needs the approval of the user and an update of that file.
