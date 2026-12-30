# Quantify error and benefit of repeated profile merging

The [current tolerance](../decisions/sparse-fold-relative-tolerance.md) applies to one replacement. Additional comparisons between exceptional profiles after products and propagation can accumulate error, especially for rare states and division.

> [!IMPORTANT]
> **Investigation required.** Run the [four-way comparison](../proposals/sparse-profile-simplification.md#implementation-order-and-checks) on a fixed indexed baseline. Separate exact sharing, proportional replacements and approximate shapes. Include unequal stationary frequencies, repeated propagation, rerooting, mixed partitions, dense oracles, full products divided by every eligible arm and candidate gains near acceptance.

Use fixed representatives and direct comparisons. Report endpoint reductions, retained bytes, downstream time, per-candidate drift, ranking changes and accepted topology changes. Check the original versus corrected scalar under independent outside evidence.

> [!IMPORTANT]
> **Decision required.** Additional tolerance-based folds could reduce retained ranges or perturb subsequent scores. Compare the error and timing distributions with exact sharing and the current folding policy before changing defaults.
