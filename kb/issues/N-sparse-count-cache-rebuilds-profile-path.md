# Sparse count cache hits rebuild the profile path

[FitchCounts::prepare](../../packages/treetime/src/partition/marginal/sparse/counts.rs) constructs a complete `ProfilePath` before testing equality with the cached path and checking each node's coverage. Branch-length updates leave these inputs unchanged. The [December benchmark](../reports/2026-12-24-sparse-insertion-model-benchmark.md#profilepathnew-on-cache-hits) measured the cost on the reference branch. The [port](../proposals/sparse-likelihood-streamlining.md) removed the block-count index, so remeasure before changing ownership.

Determine whether the optimizer can pass the prepared counts through a sequence of length-only fits with an explicit guarantee that the partition is unchanged. Keep structural validation wherever edits can change the root reference, inheritance, coverage or edge labels. A node count or tree identity alone cannot establish that guarantee.

Compare cached and fresh likelihoods, compressed edge pairs and output after length changes, a change of reference, a coverage edit and rerooting. Extend the [cache tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs). Measure preparation time and peak memory with the Ebola, mpox and Lassa reference configurations.
