# Sparse messages enumerate missing patterns before folding profiles

In `packages/treetime/src/partition/marginal/sparse/message.rs`, each group can contribute a normalization term even when its profile folds into the shared profile.

> [!IMPORTANT]
> **Investigation required.** Measure the cost on large polytomies. Bound the error in likelihood and placement gains separately from profile differences.

> [!IMPORTANT]
> **Decision required.** Keep exact terms, approximate them with additive corrections, omit small factors or merge similar groups? A profile tolerance alone gives no bound on the sum of log normalizations.

[kb/proposals/sparse-fold-missing-factors.md](../proposals/sparse-fold-missing-factors.md)
