# Measure whether batching improves indexed range counts

[PathSeq::count](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) already queries the composition index. The [December profile](../reports/2026-12-31-sparse-streamlining-profile-and-group-folding.md) attributed 2.1% of mpox cycles to the DNA index query. Repeated ancestral walks are no longer the production baseline for counts.

> [!IMPORTANT]
> **Investigation required.** Before adding a [tagged batch reader](../proposals/sparse-range-composition.md#stage-2-resolve-tagged-ranges-in-one-walk), measure how often adjacent groups revisit index blocks during message construction and fitting. Include sorting, scratch space, lazy upgrades, and the total fraction of search time available to save. Stop if batching costs more than the repeated reads.

Compare all reading modes against the test oracle with explicit exclusions, substitutions before deletions, ambiguous bases and insertions. Preserve the factor budget on wide nodes. Vary interval length independently of edit count. Keep ranges grouped throughout production paths, including retries. Direct reads of local insertion literals are allowed.
