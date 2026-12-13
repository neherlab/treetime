# Regraft walk scores one partition

`fn regraft_scores()` takes one sparse reconstruction ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)). With several partitions, the score of an insertion is the sum over partitions, the key changes are per partition, and the lengths of an insertion are optimised for the sum. Rate variation between sites comes from partitions ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md)).

## Location

`fn regraft_scores()`: [`packages/treetime/src/partition/marginal/sparse/walk.rs`](../../packages/treetime/src/partition/marginal/sparse/walk.rs)
