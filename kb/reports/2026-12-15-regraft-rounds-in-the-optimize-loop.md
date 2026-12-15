# Regraft rounds in the optimize loop

This report records steps 3 and 4 of [kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md): moves applied to the sparse partitions in place, and regraft rounds as a topology step of `treetime optimize` (`--regraft-radius N`). The algorithm is described in [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#in-the-optimize-loop).

## Setup

Each dataset was built once with the native parsimony builder (`optimize --build-tree --tree-builder native-parsimony --max-iter 0`, the inferred tree written out); the build is not deterministic between runs, so all arms start from the same built tree. Each arm runs `treetime optimize` on that tree with the default settings (GTR inferred once, merges, hoists and collapses on), with or without `--no-indels` and `--regraft-radius 2`, release build, 12 threads. The output trees were scored by IQ-TREE 3 with the topology fixed and the branch lengths optimised, under one GTR+F model per dataset fitted on the reference tree of the dataset (`data/<dataset>/tree.nwk`), so that differences between trees are comparable.

## Sequence likelihood only (`--no-indels`)

| Dataset | treetime, no regraft | treetime, regraft | Difference | IQ-TREE difference | Rounds | Time without / with |
|---|---|---|---|---|---|---|
| ebola/362 | −36,129.3 | −36,120.7 | +8.6 | +8.7 | 4 | 0.4 s / 5.8 s |
| rsv/a/1000 | −230,661.2 | −230,613.8 | +47.4 | +47.6 | 5 | 2.0 s / 18.8 s |
| mpox/clade-ii/2000 | −323,241.7 | −323,139.6 | +102.1 | +102.1 | 10 | 24 s / 1,046 s |
| sc2/5100 | −300,354.2 | −299,914.3 | +439.9 | +410.5 | 10 | 13 s / 166 s |

The mpox time includes other jobs on the machine; a round there takes 20 s at radius 2 on an idle machine. mpox and sc2 stopped at the iteration limit of 10 with rounds still moving subtrees.

IQ-TREE log-likelihoods under the fixed model, against the built (parsimony) tree and the reference tree:

| Dataset | Parsimony tree | Optimised, no regraft | Optimised, regraft | Reference tree |
|---|---|---|---|---|
| ebola/362 | −36,141.6 | −36,129.7 | −36,121.0 | −36,148.1 |
| rsv/a/1000 | −230,668.4 | −230,665.0 | −230,617.4 | −230,558.0 |
| mpox/clade-ii/2000 | −323,281.8 | −323,268.9 | −323,166.8 | −323,588.0 |
| sc2/5100 | −301,889.5 | −301,828.9 | −301,418.4 | −301,179.4 |

The regrafted trees beat the parsimony trees by 21, 51, 115 and 471 log units; they beat the reference trees of ebola and mpox, and remain 59 (rsv) and 239 (sc2) below them.

## With the indel term

With the indel term in the loop's objective, the first version judged each move by its sequence gain plus the change of the indel term on the edges it touched. The rounds still found the moves (IQ-TREE: +8.5, +40.1, +11.1 and +178.6 over the trees optimised without regraft, model refitted per tree), but the loop traded them against the indel term: on sc2/5100 the sequence log-likelihood rose by 146 and the indel term fell by 145. Without that check, every round on ebola/362 predicted and realised 30 to 40 log units of sequence gain that the indel term took back. Ebola/362 has 14,056 internal gap runs in 362 sequences and no `N`, most of them likely missing stretches coded as gaps; the indel term rewards keeping them together. On mpox, the default loop with the indel term ends 1,257 log units below the same loop without it in the sequence log-likelihood, before any regraft.

The rounds now judge the sequence likelihood alone, and the indel term enters only in a final phase that fits the branch lengths on the regrafted topology without further topology moves. On ebola/362 that phase still lowers the sequence log-likelihood by 118, from fitting the lengths to the indel counts (indel rate about 3,800 per unit length). With regraft rounds, `--no-indels` or `--gap-fill all` gives the comparison above.

## Oscillation from collapses

With zero-length edges collapsed inside the loop, mpox and sc2 alternated between two trees until the iteration limit: a regraft whose arm to a node is optimised to zero became a polytomy after the collapse, merging resolved it again, and the next round repeated the move (identical rounds of 9 moves and 18.21 log units on mpox, 3 moves and 8.48 on sc2). Without the collapse, mpox converged after 8 iterations, 36 log units above the run without regraft. The regraft phase now keeps zero-length edges and the final phase collapses them.

## Cost

On the optimised mpox/clade-ii/2000 tree (polytomies up to 48 children), one round costs about 11 s at radius 1, 20 s at radius 2 and 35 s at radius 4, against 17 s for a whole one-iteration run without rounds; the walk is all but 2.5 s of it ([kb/issues/N-optimize-regraft-walk-dominates-a-round.md](../issues/N-optimize-regraft-walk-dominates-a-round.md)). Combining the siblings of nodes with more than three children from prefix and suffix products brought the radius-1 round from about 17 s to 11 s. On the built mpox tree (a root polytomy of about 290 children) the first round takes 90 s. Branch-length optimisation is 1 to 2 s per iteration, so the coarse tolerance of the plan was not implemented.
