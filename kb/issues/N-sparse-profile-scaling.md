# Test whether sparse message size stabilizes as trees grow

The [500-tip measurements](../reports/2026-12-30-spr-stored-groups.md) show concentrated fragmentation at a wide node. They cannot distinguish growth caused by local degree, remote evidence, tree depth or accumulated coverage boundaries.

> [!IMPORTANT]
> **Investigation required.** Use the [scaling design](../proposals/sparse-profile-lifetimes.md#3-test-whether-complexity-settles-with-tree-size). Compare complete and masked versions of the same simulated alignment. Match local edit burden and degree, vary height separately, and check whether a finite genome limits apparent growth. Validate with SC2 and mpox size series.

Publish per-message distributions, worst vertices, consumer-weighted work and per-event amplification using the [census](N-sparse-profile-census.md) and [paired traces](N-sparse-profile-lifetime.md). Identify the cause of any increase before recommending changes to folding.
