# Threaded runs of the web app get slower with more threads

In the web app, a `timetree` run on `data/mpox/clade-ii/2000` with the threaded module takes longer with 4 and 8 threads than with 2. The page default of 8 threads (`DEFAULT_JOBS` in `packages/app-web/src/workers/threads.ts`) is therefore slower than 2 threads. The threads do run: the CPU time of the tab grows with the thread count, so the run does more total work with more threads.

## Evidence

Run time from the click on "Run time tree" to the finished status, Chromium on a 20-core workstation, one background tab, medians of 3 runs, Mon 28 Dec 2026. The tab CPU is the CPU time of the renderer process of the tab over the run:

| App | Module, threads | Median | Tab CPU |
| --- | --- | --- | --- |
| before the move to typed workers (`9a887e3`) | single-threaded (`?jobs=1`) | 149.3 s | 1.0 cores |
| `9a887e3` | threaded, 1 thread | 73.8 s | 1.0 to 1.1 cores |
| `9a887e3` | threaded, 2 threads | 67.0 s | 1.7 cores |
| `9a887e3` | threaded, 4 threads | 93.6 s | 3.3 cores |
| `9a887e3` | threaded, 8 threads (the page default) | 126.5 s | 6.4 cores |
| typed workers (`8aec958`) | threaded, 2 threads | 87.4 s | 1.9 to 2.2 cores |
| `8aec958` | threaded, 8 threads | 131.5 s | 6.7 to 7.0 cores |

- The total CPU time of a run grows from about 114 core-seconds with 2 threads to 810 with 8 threads (`9a887e3`), and from 165 to 881 (`8aec958`)
- Other jobs kept 0.5 to 2 cores of the workstation busy during the runs, far below its 20 cores, so the host load does not explain the curve
- Both versions of the app show the same curve, so the slowdown does not come from the transport between the page and the module

> [!IMPORTANT]
> **Investigation required.** The cause is not known. Candidates to test: the global lock of dlmalloc, which every allocation of the threaded module takes ([N-web-supported-dataset-size-undocumented.md](N-web-supported-dataset-size-undocumented.md) lists the per-edge allocations of the marginal passes and the branch length optimization), and threads that wait without yielding. Profile one run with 2 and with 8 threads in the browser, and compare the same run of the threaded module under Node.

## Fix direction

Remove the cause that the investigation finds. The `jobs` URL parameter keeps no upper limit (decided by the user, Mon 28 Dec 2026), so the fix belongs in the module or in the default. Until then, a page default of 2 threads is faster than 8 on this dataset; a change of the default needs the approval of the user and an update of [kb/decisions/web-app-webassembly-workers.md](../decisions/web-app-webassembly-workers.md) ([N-web-default-jobs-ignore-the-core-count.md](N-web-default-jobs-ignore-the-core-count.md)).

## Validation

- A `timetree` run on `data/mpox/clade-ii/2000` with 8 threads takes less time than with 2 threads in the browser
