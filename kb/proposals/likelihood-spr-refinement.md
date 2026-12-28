# Likelihood SPR refinement on the implicit representation

> [!NOTE]
> Commit `96f52259f` removed the walk and `optimize --regraft-radius`, so no likelihood refinement is available. The plan is to rebuild it on a simplified sparse representation. The measurements below are from the removed implementation.

## Goal

Refine a tree, built or given, by subtree prune-and-regraft moves that raise the sequence log-likelihood under a fixed substitution model, summed over partitions, without full node sequences: the root sequence, the Fitch substitutions of the edges and the sparse messages are the whole state. The search is judged by log-likelihood differences between trees under one model ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md), "Objective"). Rate variation between sites enters through partitions, not rate categories.

## Basis for the rebuild

Build the walk on [sparse directional edge messages](sparse-directional-edge-messages.md): both sides of an edge in one form, so that one operation carries a message in either direction and into unobserved subtrees.

A sampled experiment on `re-implement-spr-refinement` (report `2026-12-28-spr-search.md` in `fdd2f470d`) compared independent insertion origins with gaps treated as missing data, as this branch treats them. On mpox the summed fitted gain of the sampled moves fell from 442.90 to 1.52. Check what gain refinement still gives on parsimony-built trees before building the full walk.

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
