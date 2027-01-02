# Measure four-state product and normalization overhead

[combine_messages](../../packages/treetime/src/partition/marginal/sparse/message.rs) converts operand tables to log rows and normalizes products. Terminal attachment scores already use the scalar sink `combine_messages_log_lh`. The [streamlining measurements](../reports/2026-12-31-sparse-streamlining-profile-and-group-folding.md) include this change and borrowing of log tables.

> [!IMPORTANT]
> **Investigation required.** Follow [experiment A](../proposals/sparse-likelihood-primitives.md#a-products-normalization-and-output). Benchmark conversion, normalization, folding and allocation separately. Compare fixed-size log arithmetic with the generic path first. Then test guarded multiplication on ordinary probability inputs in both materialized and scalar products. Measure fallback frequency and the cost of a complete product.

Compare with the original implementation on identical inputs, including rare states, zero probabilities and nonuniform priors. Check every normalization and terminal candidate gain with the dense oracles. Keep log-space division and the general alphabet path intact.

A numerical retry must recompute the same shared row once in log space with its original multiplicity. Exercise the [range scaling test](../proposals/sparse-likelihood-primitives.md#ranges-must-stay-sparse) with a forced retry.
