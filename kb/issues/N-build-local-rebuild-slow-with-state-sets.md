# Local rebuilds became 2 to 4 times slower with state-set queries

Since queries carry state sets, every local rebuild computes the plurality sets of each internal pseudo-leaf and encodes a new query for it. This happens for every ball, although neighbouring balls share most of their pseudo-leaves. In the prototype, rebuilds of radius 3 took 85 s on `sc2/5100` (named `sc2/4500` in the report), against 26 s before state sets ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md)).

> [!IMPORTANT]
> **Investigation required.** The 26 s and 85 s are prototype timings. Measure the current time of the radius-3 rebuilds on `sc2/5100`, and the share of it that the plurality sets and the query encoding take.

## Location

`fn best_local_tree()`: [`packages/treetime/src/build/rebuild.rs#L154-L211`](../../packages/treetime/src/build/rebuild.rs#L154-L211), which calls `fn Mat.plurality_sets()` per pseudo-leaf ([`packages/treetime/src/build/rebuild.rs#L177`](../../packages/treetime/src/build/rebuild.rs#L177)).

## Fix

- Cache the plurality sets per node, and invalidate them only on splice
- In later rounds, rebuild only the balls that contain a node changed since the previous round

## One thread

The SPR rounds (`packages/treetime/src/build/spr.rs`) and the local rebuilds (`fn rebuild_round()` in `packages/treetime/src/build/rebuild.rs`) run on one thread, so `-j` does not shorten the longest phase of the native methods. Each tried ball also re-encodes up to `rebuild_max_leaves` leaves from their full sequences and copies the full-length reference, and `fn refine_mat()` in `packages/treetime/src/build/pipeline.rs` encodes every query again after each Fitch refresh: work that grows with the genome length in every round.

Measured with a development release build with 20 threads, seed 1: the native-parsimony search takes 54.0 s on `sc2/5100` (4 refinement rounds) and 39.6 s on `mpox/clade-ii/2000` (3 rounds). A parallel refinement must keep the same tree for the same seed and thread count.
