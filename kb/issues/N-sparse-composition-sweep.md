# Measure one boundary sweep for saturation and grouped counts

The [clipping experiment](../reports/2026-12-30-sparse-polytomy-saturation.md) intersects operand pieces with saturated ranges for its correction and processes the input boundaries again for grouping.

> [!IMPORTANT]
> **Investigation required.** Compare [per-span corrections](../proposals/sparse-composition-index.md#integration-and-experiments) with the existing per-arm approach, holding the count provider and saturation bound fixed. Record boundary work, queries, intervals, allocations and full search time on wide and small products. Fragmentation may make per-span counting more expensive.

Preserve explicit exclusions, divisor spread, missingness precedence and the grouping budget. Validate log corrections, individual scores and accepted batches against unclipped products. Measure any floating-point drift from reordering separately from the integer count comparison.
