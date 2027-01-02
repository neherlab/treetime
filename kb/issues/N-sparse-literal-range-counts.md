# Compare local insertion counts with indexed range counts

The [composition index](../../packages/treetime/src/partition/storage/composition_index.rs) already distinguishes short literals of up to 64 letters from longer sources. [PathSeq::count](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) uses indexed counts. The earlier traversal remains available in tests.

> [!IMPORTANT]
> **Investigation required.** Measure the current cutoff against always indexing and direct local counting using the [literal benchmarks](../proposals/sparse-range-composition.md#stage-1-index-the-literal-sources) on root and indel sources. Measure construction and memory separately from query throughput, including fragments never queried. Preserve source identity and offsets when a range clips an indel.

Test block boundaries, arbitrary slices, noncanonical positions, exclusions and multiple reading modes. Widen an interval at fixed edit count. Direct counting over an already stored insertion slice is allowed. Compare its cost with indexed queries over the same slices, including setup and reuse. Count local letter reads separately. Require no per-position ancestry lookup, likelihood work or scratch allocation. The [batch query](N-sparse-state-query-cost.md) should use the same source index.
