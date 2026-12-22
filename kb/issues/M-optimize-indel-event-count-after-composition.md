# Indel event count reduced after composition on merged edges

> [!IMPORTANT]
> **Decision required.** The Poisson indel term is a v1 addition with no v0 counterpart, so v0 cannot settle which count is correct. The options under "Possible resolutions" define different statistics (original event count, net annotation count, or sub-region count) and can change the initial rate estimate or the counts used after a merge. Choose one before changing the code.

Sparse edge composition represents the change between the two endpoints. It combines adjacent deletions, cancels opposite edits and turns a deletion followed by insertion of a different letter into a substitution. Split and whole alignments use the same alignment coordinates. Dense partitions use the current marginal estimate of each edge.

## Impact

If two consecutive edges have deletions in adjacent columns, collapsing the edges can reduce the number of deletion annotations from two to one. The Poisson term then uses one event on the merged edge. The original number of events cannot be recovered from the endpoints alone. The effect on fitted values across trees has not been measured.

## Affected code

- In [packages/treetime/src/partition/marginal/sparse/alignment_indels.rs](../../packages/treetime/src/partition/marginal/sparse/alignment_indels.rs), `fn merge_edge_pair()` handles edge merges in pruning and rerooting. `fn chain_into_child()` handles collapse and reversion hoisting. Both use `fn compose_edge_edits()`
- In [packages/treetime/src/optimize/gather.rs](../../packages/treetime/src/optimize/gather.rs), `fn gather_alignment_edge_indel_counts()` counts annotations once per alignment, including those split across partitions
- In [packages/treetime/src/optimize/indel.rs](../../packages/treetime/src/optimize/indel.rs), `fn estimate_indel_rate()` uses the initial counts. `fn EdgeIndels::recount()` updates the counts used in the likelihood after tree edits and keeps the rates

## Possible resolutions

- Track original event count separately from net annotation count during composition
- Accept annotation count as the Poisson statistic (simpler model, unmeasured bias)
- Weight the Poisson count by the number of indel sub-regions in each annotation
