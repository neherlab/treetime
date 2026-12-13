# Regraft rounds rerun the marginal passes after every batch of moves

The prototype rounds of the regraft walk ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)) apply the best non-overlapping moves of a round and then rerun the sparse marginal passes on the whole tree. Only the messages on the paths between the old and new places of the moved subtrees change. An incremental update of those messages would avoid the full passes and allow moves to be applied one at a time.

## Location

`fn regraft_scores()`: [`packages/treetime/src/partition/marginal/sparse/walk.rs`](../../packages/treetime/src/partition/marginal/sparse/walk.rs), and `fn apply_regraft()` in the same file
