# Indel rates are not refitted after branch-length updates

Recounting in `packages/treetime/src/optimize/indel.rs` retains the rates. Changing the unit rescales them in `packages/treetime/src/optimize/partition_rates.rs`.

> [!IMPORTANT]
> **Decision required.** Keep the initial estimate or refit per alignment after branch-length updates? Refitting introduces feedback between the rates and branch lengths. Compare convergence and final lengths before changing [kb/decisions/optimize-indel-contribution-to-likelihood.md](../decisions/optimize-indel-contribution-to-likelihood.md).

[kb/proposals/optimize-indel-rate-per-iteration-reestimation.md](../proposals/optimize-indel-rate-per-iteration-reestimation.md)
