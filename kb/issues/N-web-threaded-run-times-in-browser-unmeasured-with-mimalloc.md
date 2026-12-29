# Threaded run times in the browser are not measured with mimalloc

The threaded module allocates with mimalloc ([kb/decisions/web-app-webassembly-workers.md](../decisions/web-app-webassembly-workers.md), section "Allocator of the threaded build"). With dlmalloc, the default allocator of Emscripten, every allocation and free of all threads took one global lock, and threaded runs got slower with more threads, in the page and under Node. Under Node, mimalloc removed this slowdown. In the page, the run times by thread count are not measured with the mimalloc build, so the page default of 8 threads (`DEFAULT_JOBS` in `packages/app-web/src/workers/threads.ts`) has no measurement in the browser that supports it.

## Evidence

Under Node, `timetree` on `data/mpox/clade-ii/2000`, outputs byte-identical:

| Allocator | 2 threads | 8 threads |
| --------- | --------- | --------- |
| dlmalloc  | 112 s     | over 400 s |
| mimalloc  | 68.6 s    | 37.3 s    |

In the page, with dlmalloc: run time from the click on "Run time tree" to the finished status, `data/mpox/clade-ii/2000`, Chromium on a 20-core workstation, one background tab, medians of 3 runs, Mon 28 Dec 2026. The tab CPU is the CPU time of the renderer process of the tab over the run:

| App | Module, threads | Median | Tab CPU |
| --- | --- | --- | --- |
| before the move to typed workers (`9a887e3`) | single-threaded (`?jobs=1`) | 149.3 s | 1.0 cores |
| `9a887e3` | threaded, 1 thread | 73.8 s | 1.0 to 1.1 cores |
| `9a887e3` | threaded, 2 threads | 67.0 s | 1.7 cores |
| `9a887e3` | threaded, 4 threads | 93.6 s | 3.3 cores |
| `9a887e3` | threaded, 8 threads (the page default) | 126.5 s | 6.4 cores |
| typed workers (`8aec958`) | threaded, 2 threads | 87.4 s | 1.9 to 2.2 cores |
| `8aec958` | threaded, 8 threads | 131.5 s | 6.7 to 7.0 cores |

## Fix direction

Measure the same runs in the page with the mimalloc build: `?jobs=1`, 2, 4, and 8, medians of 3 runs, with the tab CPU. Record the times in [kb/decisions/web-app-webassembly-workers.md](../decisions/web-app-webassembly-workers.md) and delete this issue. When 8 threads are still slower than 2 in the page, find the cause in the browser (profile one run with 2 and with 8 threads). The `jobs` URL parameter keeps no upper limit (decided by the user, Mon 28 Dec 2026); a change of the default needs the approval of the user ([N-web-default-jobs-ignore-the-core-count.md](N-web-default-jobs-ignore-the-core-count.md)).

## Validation

- A `timetree` run on `data/mpox/clade-ii/2000` with 8 threads takes less time than with 2 threads in the page
