# The prototype ratchet search stays 0.7% above the refined reference score on Lassa

On `lassa/L/500` the prototype ratchet search reduced the Fitch score from 75,877 to 75,790 and the number of missed reference splits from 89 to 82 of 411. The reference tree, refined by the same moves, scores 75,258. That is lower than every built tree, and it keeps 406 of its splits. So the objective is not the limit: the search ends in worse local optima, and one run missed 92 splits, 66 on reference branches longer than 10 substitutions.

Building from slow sites first, or giving them more weight, makes the trees worse. Half weight for the fastest sites, and a parsimony ratchet (random reweighting of 25% of sites, eight iterations), close 0.1 points ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md), section "Site partitions and reweighting on divergent data").

## Location

`fn refine_mat()`: [`packages/treetime/src/build/pipeline.rs`](../../packages/treetime/src/build/pipeline.rs)

## Impact

Deep splits differ from the ML tree on Lassa. This can affect the root and clock estimates.

> [!IMPORTANT]
> **Investigation required.** Check the reported range of 75,674 to 75,989 substitutions and 82 to 95 missed splits with the current neighbor-joining start, SPR and rebuilds of radius 3 or 5. Measure the effect on dating.

## Fix

> [!IMPORTANT]
> **Decision required.** Options are a ratchet with site weights in the MAT score instead of rewritten alignments, or several neighbor-joining starts on resampled sites. Compare the scores across iteration counts and perturbation strengths. The proposed acceptance threshold for `lassa/L/500` is within 0.2% of the refined reference score.
