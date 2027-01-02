# Prototype local rebuilds became 2 to 4 times slower with state-set queries

Since queries carry state sets, every local rebuild computes the plurality sets of each internal pseudo-leaf and encodes a new query for it. This happens for every tried ball, although neighbouring balls can share pseudo-leaves. In the prototype, rebuilds of radius 3 took 85 s on `sc2/5100` (named `sc2/4500` in the report), against 26 s before state sets ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md)).

> [!IMPORTANT]
> **Investigation required.** The 26 s and 85 s are prototype timings. Measure the current time of the radius-3 rebuilds on `sc2/5100`, and the share of it that the plurality sets and the query encoding take.

## Location

[build_local_queries](../../packages/treetime/src/build/rebuild.rs) computes the plurality sets before checking the local problem signature. The [scaling work](../reports/2026-12-31-parsimony-builder-scaling-and-cmaple-comparison.md) added scratch-frame reuse and caching for converged problems. A cache hit avoids the search inside the ball but still pays for query preparation.

## Remaining measurement

Split query preparation time between cache hits and misses. Count repeated pseudo-leaves. If this work is substantial, compare caching their plurality sets with recomputation, including invalidation when the contributing child states change. Verify identical queries and accepted rebuilds.

## One thread

The SPR rounds (`packages/treetime/src/build/spr.rs`) and the local rebuilds (`fn rebuild_round()` in `packages/treetime/src/build/rebuild.rs`) visit nodes and centers sequentially. The builder reuses a scratch reference across balls. After a Fitch refresh, `fn rebase_queries()` in `packages/treetime/src/build/pipeline.rs` compares the references and rebases the queries in parallel only if the reference changed.

Measured with a development release build with 20 threads, seed 1: the native-parsimony search takes 54.0 s on `sc2/5100` (4 refinement rounds) and 39.6 s on `mpox/clade-ii/2000` (3 rounds). A parallel refinement must keep the same tree for the same seed and thread count.
