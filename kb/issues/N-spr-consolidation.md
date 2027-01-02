# Measure allocation and phase costs of rejected likelihood SPR prunes

The [consolidation report](../reports/2027-01-02-spr-consolidation-and-cleanup.md) verified search equivalence and measured overall performance after reusing target metadata. It left allocator calls and phase timings for rejected prunes unmeasured. Peak RSS alone cannot tell whether temporary allocations fell.

> [!IMPORTANT]
> **Investigation required.** Before changing the containers in [placement.rs](../../packages/treetime/src/partition/marginal/sparse/placement.rs), compare `555157ac4` and `8d3c64b6a` to isolate the metadata change. Measure allocation calls, bytes and exclusive time for path selection (`reaching_indices` in the consolidated code), target selection, preliminary scoring and fitting. Separate prunes with no eligible alternative, those rejected after scoring or fitting, and those yielding a candidate.

Use identical single-threaded distribution builds, fixed inputs and seeds. Include a wide node, partitioned dengue and an empty late round. Report totals and per-prune costs, check instrumentation overhead against uninstrumented runs and verify unchanged target order, fitted gains and accepted batches. Keep the [product arithmetic measurements](N-sparse-product-cost-breakdown.md) separate.
