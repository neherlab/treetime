# Regraft walk refuses subtrees whose parent is the root or a polytomy

`struct PrunedSite` requires the parent of the pruned subtree to have exactly one other child and not to be the root ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)). Subtrees below a polytomy or below the root are never moved. A polytomy parent stays after pruning and needs no joined edge; pruning below the root needs a new root.

## Location

`fn PrunedSite::new()` and `fn apply_regraft()`: [`packages/treetime/src/partition/marginal/sparse/walk.rs`](../../packages/treetime/src/partition/marginal/sparse/walk.rs)
