# The regraft walk recomputes a node's child products once per walk that passes it

At each node it passes, the walk needs, for every child edge it wants to score, the combination of the message it carries with the messages of the node's **other** children (`behind_each`, [`packages/treetime/src/partition/marginal/sparse/walk.rs`](../../packages/treetime/src/partition/marginal/sparse/walk.rs)). For more than three wanted children it builds suffix products in the output slots and sweeps forward with a running prefix.

Those prefix and suffix products depend only on the node, the stored `msg_from_child` of its child edges, and the keys of those edges, which are all fixed for the round. They do not depend on which subtree is being pruned. Every walk that passes the node rebuilds them.

This is cheap on a binary node and expensive on a polytomy hub, which is where the walks concentrate: on `mpox/2000` the rounds that follow a move walk 1,130 subtrees instead of 2,722 but score 366,000 places instead of 386,000, because [the staleness rule](../reports/2026-12-19-regraft-staleness.md) skips the cheap walks and keeps the large-neighbourhood ones, whose places per walk rise from 142 to 324. A hub's own children are in the footprint of any move at that hub, so hub walks stay due in every round.

`combine_keyed` is 44% of the run's samples at `ncov/2000` with radius 8 (inclusive, `perf` with a DWARF call graph), almost all of it under `behind_each` and `combine`.

## Fix direction

Cache the prefix and suffix products per node for the life of a round, lazily and only for nodes above some child count, since each product is a full sparse distribution and a tree of this size has as many nodes as tips. Measure the memory against the saving: at 8 threads the cache is shared, so it wants either a lock-free per-node slot or a precomputation pass over the hubs before the parallel walks start.

Unlike [the staleness rule](../reports/2026-12-19-regraft-staleness.md), this is exact: it changes no score.

## Evidence

- [kb/reports/2026-12-19-regraft-staleness.md](../reports/2026-12-19-regraft-staleness.md), "The saving is much smaller than the saving in walks"
- `perf record -F 31 -g --call-graph dwarf` on `ncov/2000`, radius 8, slack 1, 3 iterations, binary `ccf98105f`
