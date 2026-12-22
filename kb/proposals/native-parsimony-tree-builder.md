# Native parsimony tree builder

The native builder offers placement and neighbor joining, then Fitch refresh, SPR and optional local rebuilds (`packages/treetime/src/build/pipeline.rs`). The open choices below use results from the prototype.

> [!IMPORTANT]
> **Investigation required.** Check the prototype measurements on the current builder before using them to choose defaults.

### What did not work, or was not needed

| Idea | Result |
| --- | --- |
| Greedy walk from local-branching-index (LBI) peaks | Places 2 to 85% of samples worse than the exact search on real data, by up to 1900 substitutions. It is exact only on perfect phylogenies |
| Reference nodes as starting points of the exact search | Gives the same result and saves 7 to 30% of the node visits, but no wall time. The search cost is set by the tightness of the bound, not by where the search starts |
| Voronoi cells around reference nodes with a triangle-inequality certificate | Exact, but slower; it certified only 1 to 68% of the queries. Removed |
| A separate initial-topology method for low-divergence data | Not needed. Placement starts from the reference sequence and one sample |
| Farthest-first scaffolds; scaffolds optimized over several orders | No better than random order. Reached only +2.2% on Lassa |
| Batch re-placement (prune 10% of the tips, re-place them) | Helps only on Lassa (+3.0% → +2.0% after rebuilds). Each batch needs two full Fitch passes (96 s on `sc2/4500`) |
| Larger rebuild radius (5 to 6) | Same or worse than radius 3 at 2 to 4 times the cost. The rebuild of a large ball is itself a heuristic |

## Design axes
### B2. Starting tree and divergence rule

- **B2a. Placement always.** Simple. Leaves Lassa-like data 3% above the reference tree.
- **B2b. Threshold on the mean p-distance to the consensus.** Placement below the threshold, distance start above it. In `data/`, placement is as good or better up to 0.049 (dengue) and the distance start is better at 0.121 (Lassa). A threshold between these needs more divergent test sets, simulated with gamma rates, to place it.
- **B2c. Both starts, keep the better.** Robust, and with top hits affordable up to about $10^4$ samples. It roughly doubles the cost, and gains at most 0.15% outside Lassa.
- **B2d. Refuse divergent data.** As [feat-tree-infer.md](../reports/feat-tree-infer.md) recommended. The prototype shows the native builder within 0.6% on Lassa, so this is no longer necessary.

The distance matrix takes quadratic space. Options:

- **Profiles instead of the matrix,** as FastTree does: $O(n \sqrt n)$ memory and $O(n \sqrt n \log n)$ time for the joins.
- **NJ on a subsample, then placement of the rest.** The scaffold experiments suggest that the deep structure from NJ on a few hundred samples may suffice. Untested.
- **Placement onto a distance-built backbone of the most divergent clades.**

### B3. Refinement schedule

- **B3a. Fixed default.** Refresh, SPR, and radius-3 rebuilds until no gain, then stop.
- **B3b. Time budget.** Continue with batch re-placement or random restarts until a time limit. Not reproducible across machines.
- **B3d. Cold annealing first.** Break ties at random for a few rounds at low temperature (0.1 to 0.3), then use the fixed schedule. The prototype improved on `sc2/4500` and `mpox/clade-ii/2000`. Check the effect on simulations.
- **B3c. Multiple random orders, keep the best.** On Lassa, five orders ended 2.0 to 3.4% above the reference tree. Restarts reduce variance but do not replace a better start.

### B4. Neighbourhood of a local rebuild

- **B4a. Radius in branches (prototype).** Works on all datasets except `sc2/4500`. There, 41% of misplaced tips lie more than 10 branches from their split, but only 11 substitutions away (median), along ladders of single-substitution branches.
- **B4b. [recommended to test] Radius in substitutions, capped by node count.** Matches the error locality on ladder trees. Needs a size cap for polytomies: about a third of the radius-5 balls exceed 48 pseudo-leaves on `sc2/4500` and `mpox`.
- **B4c. Balls around high-homoplasy sites.** Target the rebuilds at regions where the per-site Fitch counts indicate conflict. Cheaper, but needs a rule for selecting the regions.

### B7. Support values

- **B7a. Count equally parsimonious placements per sample.** Check which ties the search visits and which it prunes.
- **B7b. SPRTA-style probabilities.** Requires likelihood scores; deferred.

### B8. Incremental update

- **B8a. Place new samples onto a saved MAT, then refine locally.** The placement and the local rebuilds work on any MAT. The existing UShER MAT reader and writer provide the format. The rebuilds should be limited to balls that contain new samples.
- **B8b. Build from scratch only.**

### B9. Dating in the acceptance criteria

- **B9a. Required.** Clock rate, root date, and node-date intervals on simulated data with known dates must match those obtained on the true topology within a stated tolerance. On real data, compare them with a reference tree. Parsimony and splits alone missed differences of 20% in the clock rate.
- **B9b. Parsimony and splits only.**

## Open research questions

- **Least-squares root on built trees.** Why does least-squares rerooting of the built `sc2/4500` tree give a 20% lower clock rate, when the outgroup-rooted estimates agree? The candidates are the 1364 tips whose root-to-tip distance differs by more than 5 substitutions, and substitution-reversion pairs on the backbone. A simulation with known dates decides which tree gives the better estimate.
- **Moves that change a subtree's root state.** State sets cover sites where the children disagree. A move that needs a state that none of the children has is still not found. matOptimize searches the full Fitch set.
- **Time-aware refinement.** Among equally parsimonious placements, choose the one that is most consistent with the sampling dates, for example by the root-to-tip residual. This would address the dating sensitivity at no parsimony cost.
- **Sparse-likelihood refinement.** The regraft walk scores moves with keyed messages ([retired](https://github.com/neherlab/treetime/blob/15a576d39363e0cfb89db73d654dfeaba82d25d0/kb/algo/sparse-regraft-walk.md)). Would a local refit suffice, should rate groups change after refinement, and does refinement improve conflicting splits on RSV and dengue?
- **Escaping local optima on divergent data.** On `lassa/L/500` the reference tree, refined by the builder, scores 0.8% below every built tree. Partitioning the sites by their number of changes and building from slow sites does not help, because slow sites are mostly rare alleles. Down-weighting the fastest sites helps marginally. Eight ratchet iterations close 0.1 points. Open: a stronger perturbation (fraction and weight of reweighted sites), ratchet moves restricted to deep subtrees, or several neighbor-joining starts on resampled sites. See [kb/issues/M-build-search-stuck-above-reference-on-divergent-data.md](../issues/M-build-search-stuck-above-reference-on-divergent-data.md).
- **Divergence threshold.** Where between p = 0.05 and 0.12 does the distance start become better? Answering this needs simulations at $\mu$ = 0.02 to 0.03 with gamma rates, and further divergent real datasets.

## Issues

Actionable items from this proposal:

- [M-build-neighbor-joining-quadratic-memory.md](../issues/M-build-neighbor-joining-quadratic-memory.md)
- [M-build-no-rule-to-choose-distance-or-placement-start.md](../issues/M-build-no-rule-to-choose-distance-or-placement-start.md)
- [M-build-rebuild-radius-in-branches-misses-ladder-errors.md](../issues/M-build-rebuild-radius-in-branches-misses-ladder-errors.md)
- [M-build-search-stuck-above-reference-on-divergent-data.md](../issues/M-build-search-stuck-above-reference-on-divergent-data.md)
- [M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md](../issues/M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md)
- [N-build-local-rebuild-slow-with-state-sets.md](../issues/N-build-local-rebuild-slow-with-state-sets.md)
- [N-build-placement-bound-ignores-which-sites-differ.md](../issues/N-build-placement-bound-ignores-which-sites-differ.md)
- [N-graph-add-edge-linear-in-polytomy-size.md](../issues/N-graph-add-edge-linear-in-polytomy-size.md)
- [N-build-native-placement-reports-no-support-values.md](../issues/N-build-native-placement-reports-no-support-values.md)
- [M-build-no-incremental-placement-onto-a-saved-tree.md](../issues/M-build-no-incremental-placement-onto-a-saved-tree.md)
- [N-build-moves-miss-root-states-absent-from-children.md](../issues/N-build-moves-miss-root-states-absent-from-children.md)
- [N-build-cold-annealing-start-untested-on-simulations.md](../issues/N-build-cold-annealing-start-untested-on-simulations.md)
- [N-build-timetree-on-built-trees-unchecked-across-datasets.md](../issues/N-build-timetree-on-built-trees-unchecked-across-datasets.md)
