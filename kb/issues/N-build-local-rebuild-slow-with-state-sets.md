# Prototype local rebuilds became 2 to 4 times slower with state-set queries

Since queries carry state sets, every local rebuild computes the plurality sets of each internal pseudo-leaf and encodes a new query for it. This happens for every tried ball, although neighbouring balls can share pseudo-leaves. In the prototype, rebuilds of radius 3 took 85 s on `sc2/5100` (named `sc2/4500` in the report), against 26 s before state sets ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md)).

> [!IMPORTANT]
> **Investigation required.** The 26 s and 85 s are prototype timings. Measure the current time of the radius-3 rebuilds on `sc2/5100`, and the share of it that the plurality sets and the query encoding take.

## Location

`fn best_local_tree()`: [`packages/treetime/src/build/rebuild.rs#L89-L157`](../../packages/treetime/src/build/rebuild.rs#L89-L157), which calls `fn Mat.plurality_sets()` per internal pseudo-leaf ([`packages/treetime/src/build/rebuild.rs#L112`](../../packages/treetime/src/build/rebuild.rs#L112)).

## Fix

- Cache the plurality sets per node, and invalidate them when the contributing child states or sets change
- In later rounds, rebuild only the balls that contain a node changed since the previous round

## One thread

The SPR rounds (`packages/treetime/src/build/spr.rs`) and the local rebuilds (`fn rebuild_round()` in `packages/treetime/src/build/rebuild.rs`) visit nodes and centers sequentially. Each tried ball copies the full-length reference but clones and rebases existing sample queries. After a Fitch refresh, `fn rebase_queries()` in `packages/treetime/src/build/pipeline.rs` compares the references and rebases the queries in parallel only if the reference changed.

Measured with a development release build with 20 threads, seed 1: the native-parsimony search takes 54.0 s on `sc2/5100` (4 refinement rounds) and 39.6 s on `mpox/clade-ii/2000` (3 rounds). A parallel refinement must keep the same tree for the same seed and thread count.
