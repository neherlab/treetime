# The walk dominates a regraft round of the optimize loop

A regraft round of `treetime optimize --regraft-radius N` ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#in-the-optimize-loop)) walks every prunable subtree of the tree. On the optimised `mpox/clade-ii/2000` tree (12 threads) a round costs about 11 s at radius 1, 20 s at radius 2 and 35 s at radius 4, against 17 s for a whole one-iteration `optimize` run without the round. Applying the chosen moves in place and checking their indel terms costs about 2.5 s of that, the walk the rest; 151 of about 3,000 subtrees propose a move at radius 1. Most of the walk scores places that no parsimony argument supports.

Step 5 of [kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md) restricts the walk to the branches that lead to places whose parsimony cost is within a few substitutions of the best, and skips subtrees whose state sets fit their place. The listed sites of an insertion are still gathered anew ([kb/issues/N-build-regraft-walk-gathers-insertion-sites-anew.md](N-build-regraft-walk-gathers-insertion-sites-anew.md)).

## Location

`fn propose_moves()`: [`packages/treetime/src/partition/marginal/sparse/regraft_round.rs`](../../packages/treetime/src/partition/marginal/sparse/regraft_round.rs); `fn regraft_round_in_partitions()`: [`packages/treetime/src/optimize/topology/regraft.rs`](../../packages/treetime/src/optimize/topology/regraft.rs)
