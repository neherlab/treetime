# Measure retained storage for directional edge messages

> [!IMPORTANT]
> **Investigation required.** Measure the saving from dropping the stored propagated child distribution and the expense of outside rows in unobserved clades. The [current structs](../../packages/treetime/src/partition/storage/sparse.rs) store three distributions per edge. Object counts alone cannot predict retained bytes.

Use four configurations from the [directional proposal](../proposals/sparse-directional-edge-messages.md).

1. Baseline with all three current distributions.
2. Two endpoints with no retained propagated views.
3. Two endpoints retaining `msg_from_child` across passes only for children of polytomies.
4. Two endpoints retaining `msg_from_child` across passes for all children.

Keep node posteriors on demand in configurations 2–4. Compare 3 and 4 with 2 to isolate caching costs. Count child propagations per pass, direct products, divisions and fallbacks by degree. Measure peak live vertex scratch and cached bytes between passes as well as post-fit storage. Include a workload that requests posteriors repeatedly.

**Decision criterion.** Compare how retained memory and propagation work grow in configurations 1 and 2. A constant factor increase can be worthwhile if one directional implementation removes special cases, duplicated state or recovery logic. Document the simplification alongside the measured cost at the largest tested size. If the new layout introduces a worse growth rate, address its cause before migration. Assess caching separately.

Use identical missing-data fits, folding settings, models and lengths on ebola/362, rsv/a/1000, mpox/clade-ii/2000 and dengue/2000. At the same post-fit checkpoint, divide total retained edge-message bytes by edge count. Include row storage, ranges, scales, capacities and caches. Count shared allocations once. Report rows by kind, bytes per edge, whole-fit memory, peak scratch and elapsed time.

Use controlled doublings as well as the real datasets. For each size report totals, the increment since the previous size and the ratio of uncached to baseline cost. A stable ratio above one is consistent with a constant factor. A rising ratio calls for a breakdown by row type, explicit exceptions, range metadata and allocation overhead. Check the trend against the operations and data structures responsible before drawing conclusions about scaling.

- Increase edge count at fixed per-edge layout on balanced trees, ladders and stars. Expect linear total retained message storage. Check for duplicated path histories or repeated ancestor searches as depth grows.
- Lengthen an unobserved interval with fixed boundaries, tables and exceptions. Expect unchanged message storage, propagated row counts and interval query counts per edge. Account for the root sequence and index preparation separately.
- Vary boundaries, distinct tables, explicit sites and degree independently. Measure the cost of fragmentation and sibling products. Check whether either representation introduces repeated work or storage proportional to a product of these quantities.

Repeat the comparisons with both caching policies to identify any growth introduced by the cache itself.
