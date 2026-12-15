# Likelihood SPR refinement on the implicit representation

## Goal

Refine a tree, built or given, by subtree prune-and-regraft moves that raise the sequence log-likelihood under a fixed substitution model, summed over partitions, without full node sequences: the root sequence, the Fitch substitutions of the edges and the sparse messages are the whole state. The search is judged by log-likelihood differences between trees under one model ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md), "Objective"). Rate variation between sites enters through partitions, not rate categories.

## What exists

| Piece | Where | State |
| ----- | ----- | ----- |
| Fitch partition of a built tree from its samples, without the alignment | `fn fitch_partition()`, `build/fitch_partition.rs` | used by `--build-tree` |
| Sparse marginal passes, summed over partitions | `partition/marginal/sparse/` | used by every command |
| Model fit, branch-length optimisation over partitions, local topology operations that update the Fitch observations in place (`collapse_edge`, `resolve_polytomies`, `insert_new_node_obs`, `reconcile_node_states`) | `optimize/run_loop.rs`, `optimize/topology/` | used by `optimize` |
| Regraft walk: scores the insertions of one pruned subtree from the stored messages, sums partitions, optimises the three lengths of the best places, applies a move | `fn regraft_scores()`, `fn apply_regraft()`, `partition/marginal/sparse/walk.rs` | prototype, no caller; validated against IQ-TREE on ebola and rsv ([kb/reports/2026-12-12-sparse-regraft-walk-prototype.md](../reports/2026-12-12-sparse-regraft-walk-prototype.md)) |
| Parsimony placement and SPR on the MAT (root + edge substitutions) | `build/placement.rs`, `build/spr.rs`, `build/mat.rs` | used by the native builder |

## Gaps

1. **The walk materialises every node sequence.** `fn regraft_scores()` calls `SparseReconstruction::fitch_sequences()` once per pruned subtree: one sequence per node and partition, 2,611 × 197 kb on `mpox/clade-ii/2000`, and keys each message by the sequence of its owner. A walk needs no sequence: moving from a node to a neighbour, it picks up the Fitch substitutions and indels of the edge it crosses, so the key of every message it carries is the key of the node it stands on plus the events it has collected since. The walk is to be rewritten on that basis.
2. **The prototype refuses subtrees whose parent is the root or a polytomy.** This is a restriction of the prototype's pruning step, not of the method: pruning a child of a polytomy leaves the parent in place with no edge to join, and a polytomy is a target like any node. The rewrite covers it, except below a root with two children ([kb/issues/N-build-regraft-walk-refuses-subtrees-below-a-binary-root.md](../issues/N-build-regraft-walk-refuses-subtrees-below-a-binary-root.md)).
3. **No test of predicted against realised gains.** A bias common to all places passes the current tests; the prototype once predicted 86 log units for 18 realised. Closed by step 1.
4. **No driver.** The prototype rounds lived in an untracked test.

## Plan

Each step is a commit series with its own tests; the measurements go into a report.

Progress (2026-12-15): steps 1 to 5 are done. `treetime optimize --regraft-radius N` runs regraft rounds under the sequence likelihood, applies the moves in place, and fits the branch lengths with the indel term only in a final phase without topology moves; measurements against the parsimony and reference trees, validated by IQ-TREE under a fixed model: [kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md](../reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md). The coarse branch-length tolerance was not implemented: branch lengths cost 1 to 2 s of a 20 s round on mpox, the walk the rest, so step 5 was the next lever. Earlier progress: [kb/reports/2026-12-14-regraft-walk-on-collected-events.md](../reports/2026-12-14-regraft-walk-on-collected-events.md).

### Step 1. Predicted against realised gains

The test of gap 3, written first so that it guards the rewrite: on a dataset of a few hundred tips, one round (walk every eligible subtree, apply the best non-overlapping moves, rerun the passes) must realise the sum of the predicted gains of the applied moves within the fold accuracy.

### Step 2. The walk on collected events

Rewrite the walk so that each carried message is keyed by the node the walk stands on and the Fitch events collected along the path from the message's owner: crossing an edge appends its substitutions and indels (and, for the key changes, the unknown ranges of its child), in the direction of travel. A site is listed where any collected event or any message lists it; elsewhere every message keys it to the current node's state, which is only ever needed at listed positions and comes from `PathStates` or from the root sequence and the events. Pruning works at any edge, also below a polytomy or the root; targets are edges and nodes (a new child of a polytomy, the pendant length optimised). Acceptance: the walk tests of `test_attach.rs` pass, extended to trees with polytomies and a polytomy root; no node sequence is built; the memory of a walk is independent of the number of nodes.

### Step 3. Rounds without explicit state

Applying a move rewrites the Fitch events of the edges whose ends change, from the events the walk collected, and updates the observations of the affected nodes, as `collapse_edge` and `insert_new_node_obs` already do in `optimize`. No partition is rebuilt from sequences or samples between rounds.

### Step 4. Refinement as a topology step of the `optimize` loop

The loop already fits the model, optimises branch lengths over partitions, reruns the passes each iteration and resolves topology in place: it collapses zero-length internal edges, merges siblings that share mutations and flips parent and child (`TopologyOps`, on by default for sparse partitions). The SPR round becomes one more topology operation after each branch-length iteration:

1. For each eligible subtree, run the walk (radius and `drop` limits) and keep its best optimised place.
2. Choose a large batch of non-overlapping moves with a predicted gain above a threshold, best first. Most likelihood changes stay local, so the stale messages of one round serve many moves.
3. Apply them as in step 3.
4. The next iteration reruns the passes and the branch lengths; stop when a round realises less than the threshold.

While the topology still changes, branch lengths are optimised coarsely (a larger relative tolerance of the solver and of the loop's convergence), and to full accuracy once a round moves nothing.

The model is fitted once, before the first round, and kept. `treetime build` and `--build-tree` call the loop on the built tree with the partition from the samples; `optimize` gets the step as a topology option for any input tree. The MAT is not needed after the build: the sparse partition carries the root sequence and the edge substitutions.

Acceptance and measurements, against the parsimony tree, under one fixed model, scored after full branch-length optimisation by `treetime optimize` and by IQ-TREE with the topology fixed: `mpox/clade-ii/2000` and `sc2/5100` (the target, low diversity), `ebola/362` and `rsv/a/1000` (the prototype's cases). Time and peak memory per round; the memory of the build-then-refine pass stays within a small factor of the build's.

### Step 5. Parsimony as the candidate filter

Done (2026-12-15): `--regraft-slack K` restricts the walk to the branches whose parsimony cost is within `K` of the best place in the radius, found by a pre-walk over the edge substitutions alone ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#the-parsimony-candidate-filter)). At slack 1 mpox keeps all of the full walk's gain at 79 % of the time and sc2 98 % at 68 %; rsv loses 15 to 20 % at every slack. Measurements: [kb/reports/2026-12-15-parsimony-candidate-filter.md](../reports/2026-12-15-parsimony-candidate-filter.md).

Restrict the walk to the branches that lead to candidate places: the places where the pruned subtree's state sets cost at most a few substitutions more than the best parsimony place, found by the placement search over the edge substitutions, with the `drop` limit still applied. Compute the likelihood only there. Measure the share of the full walk's gain the filter keeps, and the time saved, on the step-4 datasets.

### Step 6. Moves without full passes

Not planned. Large batches with stale messages and one full update per round are the intended mode ([kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md](../issues/N-build-regraft-rounds-rerun-the-marginal-passes.md)); revisit only if the step-4 measurements show the passes dominate. A backward pass takes about 0.5 s on the built mpox tree, most of it at the root polytomy.

### Later

Rate partitions by the number of Fitch changes per site, once a partitioning step splits the samples between reading and building; the walk and the loop already sum over partitions.

## Decisions (maintainer, 2026-12-14)

1. The refinement is a topology step of the `optimize` loop, next to its existing topology resolution.
2. Polytomies need no special treatment; the prototype's restriction goes with the rewrite.
3. Large batches of moves per round, then one full update; branch lengths coarse until the topology is stable.
4. The walk collects the Fitch events along its path; it builds no sequences.
5. (2026-12-15) The observed sequences take precedence over the indels: regraft rounds judge the sequence likelihood alone, and the indel term enters only in a final fit without further moves; `--no-indels` is the recommended setting with regraft rounds.
