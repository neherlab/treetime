# Sparse messages enumerate missing patterns before folding profiles

In `packages/treetime/src/partition/marginal/sparse/message.rs`, each group can contribute a normalization term even when its profile folds into the shared profile.

> [!IMPORTANT]
> **Investigation required.** Repeat the measurement under the current fold with full-product sharing and saturation. Split the pass from the walk and count missing-only, ranged-only and mixed specs per round by degree and product type. Bound the error in likelihood and placement gains separately from profile differences.

> [!IMPORTANT]
> **Decision required.** Exact enumeration preserves normalizations. Additive corrections could avoid repeated enumeration if exceptions can be recognized without constructing all patterns. The proposal gives a first-order error example even for close probability rows. Determine whether a cheap eligibility test and cumulative error bound exist.

[kb/proposals/sparse-fold-missing-factors.md](../proposals/sparse-fold-missing-factors.md)

An independent exact experiment is to [merge sorted interval streams for two or three operands](../proposals/sparse-likelihood-primitives.md#b-range-refinement-and-counting). Compare factor selections, disjoint span grouping, per-letter counts and complete product times against the current sort. Keep explicit sites and range evidence distinct.

When a shortcut is ineligible, use [exact range evaluation](../proposals/sparse-likelihood-primitives.md#ranges-must-stay-sparse). Never fall back to a loop of explicit site evaluations.
