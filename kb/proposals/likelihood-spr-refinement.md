# Likelihood SPR refinement on the implicit representation

> [!NOTE]
> Commit `96f52259f` removed the walk and `optimize --regraft-radius`, so no likelihood refinement is available. The plan is to rebuild it on a simplified sparse representation. The measurements below are from the removed implementation.

## Goal

Refine a tree, built or given, by subtree prune-and-regraft moves that raise the sequence log-likelihood under a fixed substitution model, summed over partitions, without full node sequences: the root sequence, the Fitch substitutions of the edges and the sparse messages are the whole state. The search is judged by log-likelihood differences between trees under one model ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md), "Objective"). Rate variation between sites enters through partitions, not rate categories.

## Basis for the rebuild

Build the walk on [sparse directional edge messages](sparse-directional-edge-messages.md): both sides of an edge in one form, so that one operation carries a message in either direction and into unobserved subtrees.

A sampled experiment on `re-implement-spr-refinement` (report `2026-12-28-spr-search.md` in `fdd2f470d`) compared independent insertion origins with gaps treated as missing data, as this branch treats them. On mpox the summed fitted gain of the sampled moves fell from 442.90 to 1.52. That experiment cut the supplied trees; the [headroom measurement](../reports/2026-12-29-spr-headroom.md) answers the remaining question, what gain is left on a parsimony-built tree.

### Scoring a placement

An attachment splits an edge at a new vertex and hangs the pruned subtree from it. Three messages meet there, each propagated along its own length, and `fn vertex_log_lh()` ([placement.rs](../../packages/treetime/src/partition/marginal/sparse/placement.rs)) multiplies them with the prior. The states of one endpoint of the split edge are the reference of the vertex.

The messages of the neighbours of that endpoint keep the factor sides of the passes (`FactorSide::Parent`, `FactorSide::Child`). A message of a node that is not a neighbour is a `FactorSide::Remote`: its rows come with a **key**, the positions where its node and the vertex differ, as `(position, state of the vertex, state of the node)`, and with the ranges where its side has no data. `fn cross_key()` extends a key across one edge, by the substitutions of the edge and the gap an indel leaves at one of its ends; a position where the two states meet again leaves the key. Every keyed position becomes an explicit site of the product, so shared rows are only ever read where the two references agree.

**A product leaves nothing out.** Where an arm has no data, the product takes it as the identity: a position that only one side has data at keeps that side's evidence, and a position that no side has data at gives the prior and no likelihood. This is not the convention of the passes, which leave out the range where the subtree below has no data and add its likelihood back from the message above (`fn unobserved_log_lh()`), with rows inherited from above over that range (`MissingRows::within()`). Both give the same likelihood, but only the first gives a message that is right whichever side the walk uses it on next: a range closed early is wrong as soon as the attached subtree has data there. It also needs no inherited rows and no separate term. The vertex reads the state it inherits where it has none of its own, so that the counts of the product and the composition of the vertex agree.

### The walk

Write `out[v -> w]` for the message at `v` of everything except the side of `w`. Pruning the subtree below the edge `p -> s` starts the walk at `p`, where `out[p -> w]` is the product of the remaining arms of `p`, the pruned child and `w` left out. Crossing an edge gives the recurrence: at `v`, arriving from `u`, the factors of `out[v -> w]` are `out[u -> v]` propagated to `v`, a remote factor keyed by the changes of that edge, and the fitted messages of the other neighbours of `v`. The message of the subtree below the far end of a scored edge is the fitted message of that side, which the pruning does not change, so no pass is rerun.

`struct Walk` scores every edge within a radius at its middle, with the pendant length the subtree had. Its test requires each place to give the log-likelihood of the tree it describes, rebuilt and fitted from scratch.

### Still to build

- **Lengths.** Every place is scored at the middle of the edge with the original pendant. The old walk fitted the three arms by coordinate ascent, which was worth a few log units of the gain.
- **The parsimony filter**, which decided the cost of the search. Parsimony is not monotonic along the tree: on mpox the winner of one cut appeared at radius six after two shells that gained nothing, so the filter must cover the whole radius and only then hand the surviving candidates to the likelihood. The old `drop` rule, which stops where the likelihood falls, must not decide where the walk goes. Under gaps as missing data the earlier calibration kept every measured gain at slack zero.
- **A suppressed node.** Pruning from a parent that keeps one child leaves it with two neighbours. The walk scores the two edges separately, which describes the same tree but not the same split; the old walk joined them into one edge of the summed length. It also refused to prune below a root with two children.
- **Keys of indels** list one position each. The ranges of the old walk were cheaper.
- Choosing moves that do not overlap, applying them to the partitions in place, and the rounds of the `optimize` loop, all of which the removed implementation had ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)).

## Gaps

The removed `optimize --regraft-radius N` ran the walk on a given or built tree. See [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md) for the two phases, event collection, gain checks and parsimony filter. The maintainer recommends `--no-indels` for regraft rounds: the search scores sequence likelihood alone, and the optional indel term enters only in the final fit. For the pruning restriction below a binary root and other open defects, see "Known gaps" there.

- **Builder integration**: whether to call the loop directly from `treetime build` and the shared `--build-tree` path, with the partition from the samples
- **Coarse lengths during topology changes**: the maintainer selected coarser branch lengths until the topology stabilizes, but the loop does not use separate solver and convergence tolerances for this phase. Branch lengths took 1 to 2 s of a 20 s round on mpox. The walk took most of the time
- **Candidate filter**: at slack 1 mpox kept all of the full walk's gain at 79 % of the time and sc2 kept 98 % at 68 %. On rsv every tested slack lost 15 to 20 % of the gain
- **Moves without full passes**: revisit only if the passes dominate

Acceptance and measurements, against the parsimony tree, under one fixed model, scored after full branch-length optimisation by `treetime optimize` and by IQ-TREE with the topology fixed: `mpox/clade-ii/2000` and `sc2/5100` (the target, low diversity), `ebola/362` and `rsv/a/1000` (the prototype's cases). Measure time and peak memory per round.

> [!IMPORTANT]
> **Investigation required.** Compare peak memory of the combined build and refinement with that of the build alone.

### Later

Rate partitions by the number of Fitch changes per site, once a partitioning step splits the samples between reading and building; the walk and the loop already sum over partitions.
