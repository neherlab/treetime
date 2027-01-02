# Validate memory use and equivalence of native partitioned placement

The [single-alignment path](../../packages/app-commands/src/commands/shared/built_tree.rs) resolves static plans after encoding and before native search. It passes encoded samples and the resulting layout to analysis. [Partition splitting](../../packages/treetime/src/partition/split.rs) can construct sparse subsets. The [layout tests](../../packages/app-commands/src/commands/shared/__tests__/test_hypervariable_layout.rs) cover reuse of frozen assignments.

> [!IMPORTANT]
> **Investigation required.** With uniform costs and the same sites, compare placement targets and topology under identity and regrouped layouts. Check long missing intervals and interleaved subsets. Compare the integrated analysis with a supplied-tree run on the same frozen partitions, checking per-partition likelihoods and topology.

Record release timings and peak RSS separately for each process. Distinguish the cost of rereading an alignment with a supplied tree from the cost of partitioning. See the [integrated design](../proposals/profiled-mutation-costs-and-hypervariable-partitions.md).
