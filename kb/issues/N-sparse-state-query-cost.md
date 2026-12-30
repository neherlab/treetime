# Measure repeated ancestral state reconstruction within a sparse product

[counted_groups](../../packages/treetime/src/partition/marginal/sparse/message.rs) requests counts for one group at a time. [PathStates::overrides](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) reconstructs the relevant changes along the path. The cost of repeated walks relative to range refinement is unknown.

> [!IMPORTANT]
> **Investigation required.** Follow [experiment C](../proposals/sparse-likelihood-primitives.md#c-state-access-and-explicit-sites). Measure edges visited, edits, allocations and ranges answered per traversal. Compare single-group queries with one sweep over tagged disjoint spans. Measure candidate event sorting and reference storage independently.

Use site expansion solely as a test oracle for counts and ordered results in each reading mode. Include explicit exclusions, substitutions before deletions, ambiguous bases and intervals gained by insertion. If an intermediate index is tested, include construction, memory and refresh after tree edits.

For range counts, use interval queries and sparse edit corrections even through deletions. Never loop over successive point queries. Check [scaling with interval length](../proposals/sparse-likelihood-primitives.md#ranges-must-stay-sparse).

The [batched composition proposal](../proposals/sparse-range-composition.md#stage-2-resolve-tagged-ranges-in-one-walk) defines tagged intervals, explicit exclusions, bounded batches and the three reading modes. Compare indexed single-group queries with batches in both message construction and fitting-row collection. Preserve the factor budget on wide nodes and verify exact counts before considering [checkpoints](N-sparse-composition-checkpoints.md).
