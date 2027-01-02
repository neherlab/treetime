# Measure the remaining cost of propagating inherited missing ranges

[Stage 3](../proposals/sparse-downward-tables.md#stage-3-evaluate-deferred-propagation-of-inherited-ranges) considers replacing repeated propagation along a missing path with propagation from its source over the cumulative effective distance. [JC69 measurements](../reports/2026-12-30-spr-stored-groups.md) reproduced inherited rows to roundoff. Exceptional boundary profiles can differ even at the same distance.

> [!IMPORTANT]
> **Investigation required.** After [boundary sharing](../proposals/sparse-downward-tables.md#stage-2-share-the-boundary-default-and-retain-exceptional-ranges), measure how many inherited rows are computed, retained and read in posterior construction, branch fitting and SPR. Determine whether resolving normalization during the pass already requires most of the arithmetic.

> [!IMPORTANT]
> **Decision required.** Eager propagation simplifies scalar accounting and updates. Deferred propagation can save storage at the cost of tracking source lifetimes, distances and model changes. Compare time and peak memory including any cache.

Partial answer from the [locality report](../reports/2026-12-30-sparse-message-locality.md#where-the-downward-tables-are): 915 SARS-CoV-2 and 953 mpox inherited tables sit in messages into internal nodes, and every SPR walk product evaluates them. Groups with one operand with data take a modest share of search time, as the [walk measurement](../reports/2026-12-30-sparse-message-locality.md#walk-products) shows. The same closed form gives the outside row of a subtree attached in a missing clade.

If prototyped, test the previous path against one propagation per source and distance. Use nonuniform frequencies, root missingness, exceptional ranges, effective length floors and distinct partitions. Verify likelihood scale at intermediate nodes and candidate scores after refits and accepted or rejected moves.
