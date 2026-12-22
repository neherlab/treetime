# Likelihood SPR refinement on the implicit representation

## Goal

Refine a tree, built or given, by subtree prune-and-regraft moves that raise the sequence log-likelihood under a fixed substitution model, summed over partitions, without full node sequences: the root sequence, the Fitch substitutions of the edges and the sparse messages are the whole state. The search is judged by log-likelihood differences between trees under one model ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md), "Objective"). Rate variation between sites enters through partitions, not rate categories.

## Gaps

`optimize --regraft-radius N` runs the walk on a given or built tree. See [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md) for the two phases, event collection, gain checks and parsimony filter. The maintainer recommends `--no-indels` for regraft rounds: the search scores sequence likelihood alone, and the optional indel term enters only in the final fit. Pruning below a binary root remains restricted ([kb/issues/M-optimize-regraft-walk-refuses-subtrees-below-a-binary-root.md](../issues/M-optimize-regraft-walk-refuses-subtrees-below-a-binary-root.md)).

- **Builder integration**: whether to call the loop directly from `treetime build` and the shared `--build-tree` path, with the partition from the samples ([kb/issues/M-build-likelihood-refinement-only-in-optimize.md](../issues/M-build-likelihood-refinement-only-in-optimize.md))
- **Coarse lengths during topology changes**: the maintainer selected coarser branch lengths until the topology stabilizes, but the loop does not use separate solver and convergence tolerances for this phase. Branch lengths took 1 to 2 s of a 20 s round on mpox. The walk took most of the time ([kb/issues/N-optimize-regraft-walk-dominates-a-round.md](../issues/N-optimize-regraft-walk-dominates-a-round.md))
- **Candidate filter**: at slack 1 mpox kept all of the full walk's gain at 79 % of the time and sc2 kept 98 % at 68 %. On rsv every tested slack lost 15 to 20 % of the gain
- **Moves without full passes**: revisit only if the passes dominate ([kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md](../issues/N-build-regraft-rounds-rerun-the-marginal-passes.md))

Acceptance and measurements, against the parsimony tree, under one fixed model, scored after full branch-length optimisation by `treetime optimize` and by IQ-TREE with the topology fixed: `mpox/clade-ii/2000` and `sc2/5100` (the target, low diversity), `ebola/362` and `rsv/a/1000` (the prototype's cases). Measure time and peak memory per round.

> [!IMPORTANT]
> **Investigation required.** Compare peak memory of the combined build and refinement with that of the build alone.

### Later

Rate partitions by the number of Fitch changes per site, once a partitioning step splits the samples between reading and building; the walk and the loop already sum over partitions.
