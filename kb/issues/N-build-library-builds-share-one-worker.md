# Library builds of one process share one worker thread

The library calls of `cmaple`, `iqtree`, `fasttree`, `raxml-ng`, `raxml8`, and `veryfasttree` run on one worker thread per process, because the libraries keep global state (`packages/treetime-phylo-sys/src/worker.rs`). A second build waits in a queue of 64 until the first ends, and a full queue rejects the next build. A cancelled build that waits in the queue keeps its copy of the alignment until the worker reaches it. Meanwhile a job without a library build can run Rayon work next to the OpenMP (`cmaple`, `iqtree`, `fasttree`, `veryfasttree`) or `pthreads` (`raxml-ng`, `raxml8`) threads of the running build, so the two can use twice the cores.

## Impact

On the desktop and in `app-server`, concurrent runs of library methods wait for each other without a "queued" state, and cancelled queued builds hold memory.

## Fix direction

Report a queued build as queued, drop the alignment of a withdrawn build at once, and size the threads of a library build by the threads that other jobs leave free.
