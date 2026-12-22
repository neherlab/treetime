# Regraft rounds rerun the marginal passes after every batch of moves

The regraft rounds of the `optimize` loop ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#in-the-optimize-loop)) apply the best non-overlapping moves of a round to the Fitch observations in place, one at a time, and then rerun the sparse marginal passes on the whole tree once. Forward messages also depend on the parent message (`packages/treetime/src/partition/marginal/sparse/forward.rs`), so changes can propagate into side branches. Scoring later moves against the changed tree would also require new proposals: the loop selects the entire batch before applying it. The proposal keeps one full update per round unless the measurements show that the passes dominate ([kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md)); in the reported `mpox/clade-ii/2000` run the walk dominated ([N-optimize-regraft-walk-dominates-a-round.md](N-optimize-regraft-walk-dominates-a-round.md)).

## Location

`fn regraft_round_in_partitions()`: [`packages/treetime/src/optimize/topology/regraft.rs`](../../packages/treetime/src/optimize/topology/regraft.rs); `fn regraft_in_loop()`: [`packages/treetime/src/optimize/run_loop.rs`](../../packages/treetime/src/optimize/run_loop.rs)
