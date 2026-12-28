# Measure retained storage for directional edge messages

> [!IMPORTANT]
> **Investigation required.** The redesign of December 2026 dropped the stored propagated child distribution: each edge now keeps `msg_to_parent` and `msg_to_child`, and polytomies of four or more children divide out of a log-space product built once per node instead of retaining `msg_from_child`. Node posteriors are still stored. Measure the saving of computing them on demand and the expense of rows in unobserved clades. Object counts alone cannot predict retained bytes.

Use four configurations from the [directional proposal](../proposals/sparse-directional-edge-messages.md).

1. Baseline before the redesign, with three distributions per edge (`59208f9e1` or earlier).
2. The current layout: two endpoints with no retained propagated views, node posteriors stored.
3. Two endpoints with node posteriors computed on demand.
4. Configuration 3 retaining propagated child messages across passes for children of polytomies.

Compare 3 with 2 to isolate the cost of stored posteriors and 4 with 3 to isolate caching costs. Count child propagations per pass, direct products, divisions and fallbacks by degree. Measure peak live vertex scratch and cached bytes between passes as well as post-fit storage. Include a workload that requests posteriors repeatedly.

**Decision criterion.** Compare how retained memory and propagation work grow in configurations 1 and 2. A constant factor increase can be worthwhile if one directional implementation removes special cases, duplicated state or recovery logic. Document the simplification alongside the measured cost at the largest tested size. If the new layout introduces a worse growth rate, address its cause before migration. Assess caching separately.

Use identical fits, folding settings, models and lengths on ebola/362, rsv/a/1000, mpox/clade-ii/2000 and dengue/2000. At the same post-fit checkpoint, divide total retained edge-message bytes by edge count. Include row storage, ranges, scales, capacities and caches. Count shared allocations once. Report rows by kind, bytes per edge, whole-fit memory, peak scratch and elapsed time.

Use controlled doublings as well as the real datasets. For each size report totals, the increment since the previous size and the ratio of uncached to baseline cost. A stable ratio above one is consistent with a constant factor. A rising ratio calls for a breakdown by row type, explicit exceptions, range metadata and allocation overhead. Check the trend against the operations and data structures responsible before drawing conclusions about scaling.

- Increase edge count at fixed per-edge layout on balanced trees, ladders and stars. Expect linear total retained message storage. Check for duplicated path histories or repeated ancestor searches as depth grows.
- Lengthen an unobserved interval with fixed boundaries, tables and exceptions. Expect unchanged message storage, propagated row counts and interval query counts per edge. Account for the root sequence and index preparation separately.
- Vary boundaries, distinct tables, explicit sites and degree independently. Measure the cost of fragmentation and sibling products. Check whether either representation introduces repeated work or storage proportional to a product of these quantities.

Repeat the comparisons with both caching policies to identify any growth introduced by the cache itself.
