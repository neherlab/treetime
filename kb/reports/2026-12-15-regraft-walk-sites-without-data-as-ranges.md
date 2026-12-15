# The regraft walk handles sites without data as ranges

The probes of [kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md](2026-12-15-regraft-rounds-in-the-optimize-loop.md) found that about 90 % of the regraft walk's cost was per-site handling of sites without data: the frame of each combination listed every site of its `non_char` ranges, and every unknown range of a child entered the walk keys through `fn edge_event_ranges()`. This report records the change that replaces this enumeration with ranges, in two steps, and a third step that was not adopted. The design is in [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#keyed-messages).

## Setup

The optimised trees of the step-4 report (`*_none.nwk`, the loop without regraft rounds on the native parsimony build), `treetime optimize --no-indels --max-iter 1 --regraft-radius 1`, release build, 12 threads. The time is from the model line of the log to the line of the round, so it includes the first likelihood pass (1 to 2 s); repeated runs vary by up to 1 s. Listed sites are thread sums over one round, from temporary counters in `fn keyed_sites()`.

## Steps

1. **Inherited state at the `N` runs.** The walk reads node states through an inherited view (`PathStates::inherited()`): over its unknown ranges, a node has the state of its closest ancestor with data. The child's unknown ranges leave the edge events of the keys, and the frame's unknown ranges enter the group specs as ranges, counted with the inherited states on top of the frame composition. Only gaps are still listed per site.
2. **The outside message as groups.** `fn outside_message()` filled the parent's posterior into every site of the child's no-data range, and the walk carried these entries into every combination further along. It now takes the parent's listed posteriors as explicit sites and the rest of the range as the groups of `fn outside_groups()`, which the forward pass builds for the same range.

| Dataset | Walk | Model to end of round | Moves | Predicted gain | Realised gain | Places |
|---|---|---|---|---|---|---|
| mpox/clade-ii/2000 | before | 11.9 s | 151 | 372.9 | 372.9 | 26,117 |
| | step 1 | 5.7 s | 157 | 391.5 | 391.4 | 26,117 |
| | step 2 | 3.9 s | 157 | 391.5 | 391.4 | 26,117 |
| sc2/5100 | before | 10.5 s | 127 | 176.8 | 179.4 | 80,147 |
| | step 1 | 8.5 s | 143 | 206.5 | 207.6 | 80,147 |
| | step 2 | 7.5 s | 143 | 206.5 | 207.6 | 80,147 |

Listed sites on sc2/5100: after step 1, 41.3 million, of which 18.4 million at frame gaps, 14.7 million in frame `N` ranges (all but 7,000 of them because a message lists the site, the outside fill carried along) and 8.1 million with data. After step 2, 27.3 million: 18.4 million at gaps, 0.8 million in `N` ranges, 8.1 million with data. On mpox/clade-ii/2000 after step 2, 11.0 million: 8.6 million at gaps, 0.5 million in `N` ranges, 1.9 million with data.

## The scores changed in step 1

Step 1 changes the moves, step 2 does not. With the outside lookup of step 1 switched back to the old reading of node states, the round reproduces the old moves and gains exactly (151 moves and 372.9 on mpox, 127 and 179.4 on sc2), so the grouping itself leaves the scores unchanged and the difference comes from the lookup. The old walk read `N` as the state of a parent whose subtree has no data at a site, found no outside posterior for it and left the outside factor out there; at such a site the pruned subtree has no data either, so the term should be the likelihood of the rest of the tree at every place. The inherited state finds the posterior of the closest ancestor with data. A walk case with an `N` run shared by a clade and its inner node (`CLADE_N_RUN` in `__tests__/test_attach.rs`) fails four tests on the old walk, among them the score of the own place against the tree likelihood, and passes on the new one.

## Not adopted: gaps by the inherited state

Step 3 took the inherited state over every site without data, gaps under deletions included, with the no-data ranges of the backward edges (branch `wip/walk-gaps-inherited`). It is slower on sc2/5100 and no faster on mpox/clade-ii/2000:

| Dataset | Step 2, two runs | Step 3, two runs |
|---|---|---|
| sc2/5100 | 7.7 s, 8.3 s | 9.3 s, 9.2 s |
| mpox/clade-ii/2000 | 4.2 s, 3.9 s | 4.0 s, 4.0 s |

The frame gaps leave the listed sites, but 10.5 million of the remaining 21.4 million listed sites on sc2/5100 lie in the frames' no-data ranges because a message lists them: under a deletion the forward pass lists the outside posterior site by site (`under_indels` of `fn compute_msg_to_child()`), since the Fitch state there is the gap and not the inherited state, and every node below carries these entries in its `Outside`. The gap ranges also split the group specs, from 1.7 to 6.1 million. The step pays off only once the passes key the outside posterior across gaps by the inherited state.

## Loop at the iteration limit

At `--max-iter 1` the sc2/5100 run of step 1 failed after the round with `edge_subs() called before marginal inference populated subs_ml`. The regraft phase evaluates at the start of each iteration, so the merges and hoists of its last iteration had no substitution estimates when the final phase gathered its initial guess. The phase now evaluates once more when it stops at the iteration limit. The old walk did not fail on this tree, but nothing prevented it; a test that collapses internal edges of the perturbed Zika tree into polytomies, so that the loop merges, reproduces the failure without the fix (`test_the_optimize_loop_fits_the_regrafted_tree_when_the_regraft_phase_reaches_the_iteration_limit`).

## Not adopted: gaps as missing data during the regraft phase

The regraft phase already scores gaps as missing data (no indel term), so replacing every `-` by `N` in the alignment for the regraft phase, and inferring the indels on the final topology, leaves the objective unchanged: the first log-likelihood moves by 0.14 on sc2/5100 and 0.006 on mpox/clade-ii/2000, and the moves are the same. It would remove the gap case from the walk, but the round is slower on sc2/5100 (10.0 s against 6.4 s, two runs each, after the first likelihood pass) and only 0.5 s faster on mpox/clade-ii/2000. The cause was not measured; a likely one is that a deletion shared by a clade, cheap as listed gap sites, becomes an `N` range that every combination below counts again through the ancestor with data.

## Gaps by the inherited state after the forward change

The forward pass no longer lists the outside posterior under deletions site by site (its groups cover the whole no-data range), which leaves the outputs of `ancestral` byte-identical on mpox/clade-ii/500 and sc2/2844, with and without imputation, and the round time unchanged (sc2/5100 7.6 s against 7.3 and 8.1 s before). Step 3 on top of it is still slower on sc2/5100 (8.8 s and 9.5 s against 7.7 s and 7.9 s) and equal on mpox/clade-ii/2000 (3.95 s and 4.23 s against 4.03 s and 3.95 s), with the same moves. The listed sites per round on sc2/5100 fall to 20.9 million (2.9 million at frame gaps with data below, 9.9 million in frame no-data ranges where a message lists the site, 8.1 million with data), but the group specs rise from 1.7 to 6.2 million: every gap range cuts the pieces of the table, and each piece is counted through the ancestors with data. Listing the gap sites is cheaper than these pieces, so the walk keeps listing them; the step is kept in a stash.
