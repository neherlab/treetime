# Compare local insertion counts with indexed range counts

In [PathSeq::count](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) a resolved indel slice is counted by iterating over its letters. Repeated ancestral queries can therefore reread a long deleted sequence. Root counts already use block totals with bounded partial scans.

> [!IMPORTANT]
> **Investigation required.** Compare the [indexed literal designs](../proposals/sparse-range-composition.md#stage-1-index-the-literal-sources) on root and indel sources. Measure construction and memory separately from query throughput, including fragments never queried. Preserve source identity and offsets when a range clips an indel.

Test block boundaries, arbitrary slices, noncanonical positions, exclusions and multiple reading modes. Widen an interval at fixed edit count. Direct counting over an already stored insertion slice is allowed. Compare its cost with indexed queries over the same slices, including setup and reuse. Count local letter reads separately. Require no per-position ancestry lookup, likelihood work or scratch allocation. The [batch query](N-sparse-state-query-cost.md) should use the same source index.
