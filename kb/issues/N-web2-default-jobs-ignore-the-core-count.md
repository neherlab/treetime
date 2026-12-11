# The web app runs with 8 threads regardless of the device

Without a `jobs` URL parameter, every web run uses 8 threads (`DEFAULT_JOBS` in `packages/app-web2/src/backend/threads.ts`), whatever the number of cores of the device; `navigator.hardwareConcurrency` is not read. The threaded module then starts 17 web workers ([N-web2-thread-pool-started-for-every-job.md](N-web2-thread-pool-started-for-every-job.md)), and on a device with 2 or 4 cores the extra threads only compete; the OpenMP threads of the tree-building libraries are clamped to the processor count that the runtime reports.

## Fix direction

Default the job count to `navigator.hardwareConcurrency`, bounded above by 8, and keep the `jobs` URL parameter as the override.
