# Measure the remaining cost of propagating inherited missing ranges

[Stage 3](../proposals/sparse-downward-tables.md#stage-3-evaluate-deferred-propagation-of-inherited-ranges) considers replacing repeated propagation along a missing path with propagation from its source over the cumulative effective distance. [JC69 measurements](../reports/2026-12-30-spr-stored-groups.md) reproduced inherited rows to roundoff. Exceptional boundary profiles can differ even at the same distance.

> [!IMPORTANT]
> **Investigation required.** After [boundary sharing](N-sparse-boundary-default.md), measure how many inherited rows are computed, retained and read in posterior construction, branch fitting and SPR. Determine whether resolving normalization during the pass already requires most of the arithmetic.

> [!IMPORTANT]
> **Decision required.** Eager propagation simplifies scalar accounting and updates. Deferred propagation can save storage at the cost of tracking source lifetimes, distances and model changes. Compare time and peak memory including any cache.

If prototyped, test the previous path against one propagation per source and distance. Use nonuniform frequencies, root missingness, exceptional ranges, effective length floors and distinct partitions. Verify likelihood scale at intermediate nodes and candidate scores after refits and accepted or rejected moves.
