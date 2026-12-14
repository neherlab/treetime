# Regraft walk refuses subtrees below a root with two children

Since 2026-12-14 the walk prunes subtrees below polytomies and below a root polytomy ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)). A subtree whose parent is a root with exactly two children is still refused (`fn prunable()`): pruning it removes the root and makes the other child the root, which `fn apply_regraft()` does not do, and the walk has no message to start from above that child other than the root prior.

## Location

`fn PrunedSite::new()`, `fn prunable()` and `fn apply_regraft()`: [`packages/treetime/src/partition/marginal/sparse/walk.rs`](../../packages/treetime/src/partition/marginal/sparse/walk.rs)
