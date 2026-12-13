# Timing, parity, and failure checks of the RAxML-NG, RAxML 8, and VeryFastTree archives did not run

The RAxML-NG, RAxML 8, and VeryFastTree archives of `binarylandia/build_phylo` (`main` at `db2b92a`, not yet in a published release) pass their consumer checks, but four kinds of checks were left out: cancel latency and the gaps between cancel questions, link-time optimization (LTO), upstream parity sweeps, and recovery after failures of `pthreads` archives. The results below come from single runs on a build host of 20 hardware threads that other jobs loaded; they are partial evidence, not measurements. Without the checks, the README of `build_phylo` and the archive headers give no cancel bound for RAxML-NG and RAxML 8, and the parity of the archives with the upstream programs rests on a few option sets.

## Cancel latency and poll gaps

| Archive      | Evidence                                                                                                                                                                                                                                                                                    |
| ------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| RAxML-NG     | Not measured. The cancel points are coarser than the rule of `include/tt_build.h` ("at least once per placed sequence and per node of each tree traversal"): one optimization of a model parameter runs whole likelihood traversals without a question, which `include/tt_raxmlng.h` states |
| RAxML 8      | No bound. One plain run (1,200 sequences of 240 sites, `-f d -i 5`, load average 47 to 62) had a largest gap of 6.8 s, at progress 0.850, between the CAT searches and the final GAMMA stage                                                                                                |
| VeryFastTree | `data/rsv/a/2000`, load average 46 to 78: the call returned 0.004 to 0.135 s after the first true answer; the largest gap was 1.2 to 2.3 s with 1 thread (during the joins) and 3.6 to 5.7 s with 4 threads (ML NNI round 1). `include/tt_veryfasttree.h` states these values               |

With several threads, VeryFastTree asks only on the thread of the call, which waits at the implicit barrier of each partitioned parallel loop until the slowest thread ends. A shorter bound needs `nowait` on these loops and a wait loop that asks `is_cancelled`, then new builds of all targets and a new parity run.

To do: measure, on a quiet host, the latency after cancels at several times and the largest gap over a whole run, with 4 threads on `data/rsv/a/2000` (the `fast` preset for RAxML-NG), and state the bounds in the archive headers, the `build_phylo` README, and the docs of TreeTime.

## Link-time optimization

`LTO_LIBRARIES` of `scripts/main` stays `cmaple`, so the three libraries build without LTO.

- RAxML-NG, RAxML 8: not timed
- VeryFastTree: one pair of runs started at the same time (OpenMP archive, 4 threads, `data/rsv/a/2000`, load average 21 to 24) took 266.6 s without and 267.3 s with LTO, with the same tree. Each `src/impl/*.cpp` unit already holds the whole tree code of one precision. The alternating runs that a decision needs were not comparable (the load rose from 58 to 118)

To do: alternating runs without and with LTO under the same load, and LTO only at a gain of at least 5 %.

## Run times

- **RAxML 8, CPU time per call** (plain archive, 1 thread, 1,200 sequences of 240 sites): `-f d -i 5` 157.5 s, `-f d -i 5 -F` 56.9 s, `-f E -i 5` 10.4 s, `-f d -y` 0.8 s
- **RAxML 8 with threads**: on 300 sequences of 240 sites (`-f d -i 5`, all runs at the same time, load average 70 to 95), the upstream program took 99.8 s with 1 thread and 298 s with 4 threads, and the archive source with upstream flags took 541 s with 4 threads. The busy-spin barriers of RAxML 8 lose time when the host has more runnable threads than processors. A wait that spins and then sleeps lowered the CPU time of the 4-thread run from 926 to 133 CPU-s, but it changes the waits of upstream and is not applied
- **1,200-sequence consumer checks**: each check prints its seconds and the load average; no separate timing ran

To do: 1-thread and 4-thread times of the three archives against the upstream programs on a quiet host, the spin-then-sleep wait of RAxML 8 against busy waiting, and a note in the TreeTime docs when threads make `raxml8` slower.

## Upstream parity

`shim/raxmlng/CMakeLists.txt` and `shim/raxml8/CMakeLists.txt` build the unpatched programs `raxml-ng-upstream` and `raxml8-upstream` with the compiler and flags of the archive (`RAXMLNG_UPSTREAM_SOURCE_DIR`, `RAXML8_UPSTREAM_SOURCE_DIR`).

- **RAxML-NG**: no sweep. The unpatched program built without threads and with assertions aborts in `balance_load_coarse()` on every search; patch 0012 fixes it in the archive. `topology: rbs` has no upstream reference ([N-build-raxmlng-rbs-topology-hangs-upstream.md](N-build-raxmlng-rbs-topology-hangs-upstream.md))
- **RAxML 8**: two comparisons gave the upstream tree: `-f T -c 25` on `data/zika/86`, and `-f d -i 5` with 1 thread on 1,200 sequences of 240 sites
- **VeryFastTree**: the default preset, single precision, and one non-default value per field with 1 thread, and 5 thread settings with 4 threads, on `data/zika/86` and `data/flu/h3n2/500`, gave the upstream tree in all 62 sets, at `build_phylo` `b6e3d79`. Patches 0013 to 0018 came later; patch 0016 adds the per-thread sums in thread order, so runs with more than 1 thread can differ from upstream in the last bits and in rare cases in the tree. No baseline exists for them

To do: for each archive, every preset and one non-default value per field with 1 thread, and the thread settings with 4 threads, on `data/zika/86` and `data/flu/h3n2/500`, against the unpatched program; for VeryFastTree with 4 threads, against the upstream program with patch 0016 applied.

## Failure recovery of the `pthreads` archives

Not run for RAxML-NG or RAxML 8. The check links a probe with `-Wl,--wrap=` on the allocators and `pthread_create`, fails one allocation on the calling thread or on a worker thread, fails each `pthread_create` of a call, and cancels at a barrier; after each failure it checks that the process has no extra thread and that the next call gives the first tree again.

RAxML 8 also lacks, in the checks of `build_phylo` `main`: the floating-point control register on the failure and cancel paths (one successful call kept the control bits), the rejection of a 256-byte name by the archive, 1-thread `pthreads` against plain on `data/flu/h3n2/500` (equal on `data/zika/86`), and the 1,200-sequence check on a native aarch64 host (the qemu runs skip it). The stack size of the worker threads is part of [N-build-library-thread-stack-sizes-unverified.md](N-build-library-thread-stack-sizes-unverified.md).
