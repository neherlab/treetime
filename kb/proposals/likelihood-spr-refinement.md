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

1. **The walk materialises every node sequence.** `fn regraft_scores()` calls `SparseReconstruction::fitch_sequences()` once per pruned subtree: one sequence per node and partition, 2,611 × 197 kb on `mpox/clade-ii/2000`. The keys it needs are lookups of the Fitch state at listed positions, which `PathStates` and `NodeSeq` give from the root sequence and the edge events.
2. **Polytomies and the root are excluded** ([kb/issues/N-build-regraft-walk-refuses-root-and-polytomy-parents.md](../issues/N-build-regraft-walk-refuses-root-and-polytomy-parents.md)). Built trees are mostly polytomies: the builder collapses empty internal edges, and the root of the built mpox tree has 292 children. Without them most subtrees of a built tree cannot move, and no subtree can join a polytomy.
3. **No test of predicted against realised gains** ([kb/issues/M-build-regraft-walk-predicted-gains-unchecked-against-realised.md](../issues/M-build-regraft-walk-predicted-gains-unchecked-against-realised.md)). A bias common to all places passes the current tests; the prototype once predicted 86 log units for 18 realised.
4. **No driver.** The prototype rounds lived in an untracked test.
5. **Cost at large polytomies.** Combining the 292 children of the mpox root takes 0.5 s per backward pass ([kb/proposals/sparse-fold-missing-factors.md](sparse-fold-missing-factors.md)); a walk that passes the root combines the 291 others for every subtree it carries across.
6. **Full passes after every batch** ([kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md](../issues/N-build-regraft-rounds-rerun-the-marginal-passes.md)).

## Plan

Each step is a commit series with its own tests; the measurements go into a report.

### Step 1. The walk without node sequences

Replace the per-node sequences of the walk with `PathStates` lookups (the key of a node at a position, and the positions where two keys can differ, which the walk already gathers from the edge events). Acceptance: the walk tests of `test_attach.rs` pass unchanged; no `NodeMap<Arc<Seq>>` in the walk; the memory of one walk on the mpox tree is independent of the number of nodes.

### Step 2. Predicted against realised gains

The test of gap 3: on a dataset of a few hundred tips, one round (walk every eligible subtree, apply the best non-overlapping moves, rerun the passes) must realise the sum of the predicted gains of the applied moves within the fold accuracy. It guards every later step.

### Step 3. Polytomies and the root

- Prune a child of a polytomy: the parent keeps its other children, no edge is joined, and the outside message at the pruned edge is the parent's message without that child.
- Prune below the root: the other child becomes the root, or, at a polytomy root, the root keeps its other children.
- Regraft onto a node as well as an edge, the parsimony placement's `Target::Node`: the subtree becomes one more child, with the pendant length optimised and the node's other lengths kept.
- Carrying a message across a polytomy combines its other children once per walk, not once per subtree: cache the combination of all children and divide out one at a time where the fold allows, or carry it as a product and accept the cost until the folding proposal lands.

Acceptance: the walk tests extended to trees with polytomies and a polytomy root, against the recomputed log-likelihood.

### Step 4. Refinement as a topology step of the `optimize` loop

The loop already fits the model, optimises branch lengths over partitions, reruns the passes each iteration and applies topology operations that update the Fitch observations in place. The SPR round becomes one more topology operation after each branch-length iteration:

1. For each eligible subtree, run the walk (radius and `drop` limits) and keep its best optimised place.
2. Choose non-overlapping moves with a predicted gain above a threshold, best first.
3. Apply them (`fn apply_regraft()`), and update the Fitch substitutions of the edges whose ends change, and the observations of the affected nodes, as `collapse_edge` and `insert_new_node_obs` do; reconcile the node states.
4. The next iteration reruns the passes and the branch lengths; stop when a round realises less than the threshold.

The model is fitted once, before the first round, and kept. `treetime build` and `--build-tree` call the loop on the built tree with the partition from the samples; `optimize` gets the step as a topology option for any input tree. The MAT is not needed after the build: the sparse partition carries the root sequence and the edge substitutions.

Acceptance and measurements, against the parsimony tree, under one fixed model, scored after full branch-length optimisation by `treetime optimize` and by IQ-TREE with the topology fixed: `mpox/clade-ii/2000` and `sc2/5100` (the target, low diversity), `ebola/362` and `rsv/a/1000` (the prototype's cases). Time and peak memory per round; the memory of the build-then-refine pass stays within a small factor of the build's.

### Step 5. Parsimony as the candidate filter

Restrict the walk to the branches that lead to candidate places: the places where the pruned subtree's state sets cost at most a few substitutions more than the best parsimony place, found by the placement search over the edge substitutions, with the `drop` limit still applied. Compute the likelihood only there. Measure the share of the full walk's gain the filter keeps, and the time saved, on the step-4 datasets.

### Step 6. Moves without full passes

Update the messages on the paths between the old and new places of a move, so moves can be applied one at a time ([kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md](../issues/N-build-regraft-rounds-rerun-the-marginal-passes.md)). Only if the step-4 measurements show the passes dominate: a backward pass takes about 0.5 s on the built mpox tree, most of it at the root polytomy.

### Later

Rate partitions by the number of Fitch changes per site, once a partitioning step splits the samples between reading and building; the walk and the loop already sum over partitions.

## Decisions for the maintainer

1. Where the refinement lives: as a topology step of the `optimize` loop (recommended: it shares the model, branch lengths, partition sum and local topology updates), or as a separate stage of the builder.
2. Polytomies: let the search resolve them (node targets, and moves out of polytomies), or keep the builder's collapsed polytomies and only move whole subtrees between them.
3. Moves per round: a batch of non-overlapping moves per pass (the prototype), or one at a time once step 6 exists.
