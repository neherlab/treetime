# Assess composition checkpoints alongside batched range queries

The [batched reader](N-sparse-state-query-cost.md) can still visit a deep ancestral path once per batch. The cost remaining after batching is unknown.

> [!IMPORTANT]
> **Investigation required.** Measure residual depth, query volume and edit density by node. Replay identical single-query and batched traces with the [persistent block prototype](../proposals/sparse-composition-index.md#data-structure-to-prototype). Use the [checkpoint comparison](../proposals/sparse-range-composition.md#stage-3-consider-checkpoints-only-if-depth-still-matters) to quantify the storage tradeoff. Include construction, retained bytes and invalidation after topology or Fitch changes.

> [!IMPORTANT]
> **Decision required.** Root-only indexing keeps snapshot ownership simple. Sparse checkpoints reduce depth at selected nodes. A persistent block tree bounds lookup depth but adds path copying and range-update complexity. Compare total cost on identical traces before choosing additional storage.

Check all reading modes, clipped indels and reversions against the indexed root walk. Keep compressed interval replacements and verify accepted and rejected moves against a fresh reconstruction.
