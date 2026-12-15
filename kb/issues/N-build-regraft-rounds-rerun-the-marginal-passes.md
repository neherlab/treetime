# Regraft rounds rerun the marginal passes after every batch of moves

The regraft rounds of the `optimize` loop ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#in-the-optimize-loop)) apply the best non-overlapping moves of a round to the Fitch observations in place, one at a time, and then rerun the sparse marginal passes on the whole tree once. Only the messages on the paths between the old and new places of the moved subtrees change. An incremental update of those messages would avoid the full passes and let later moves of a round be scored against the moved tree. The plan keeps one full update per round unless the measurements show that the passes dominate ([kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md), step 6); on `mpox/clade-ii/2000` the walk does ([kb/issues/N-optimize-regraft-walk-dominates-a-round.md](N-optimize-regraft-walk-dominates-a-round.md)).

## Location

`fn regraft_round_in_partitions()`: [`packages/treetime/src/optimize/topology/regraft.rs`](../../packages/treetime/src/optimize/topology/regraft.rs); `fn regraft_in_loop()`: [`packages/treetime/src/optimize/run_loop.rs`](../../packages/treetime/src/optimize/run_loop.rs)
