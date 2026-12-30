# Keep insertion spans in SPR path keys

Likelihood keys and parsimony keys are separate. [PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) caches per edge the source-based likelihood changes and, on first request by the walk, the parsimony changes. The parsimony list compares each insertion with the parent read through deletions, so gap-to-sequence counts every inserted letter whichever insertion keys the likelihood rows. The [walk](../../packages/treetime/src/partition/marginal/sparse/placement.rs) computes costs once per search and passes them to scoring. Marginal passes and posterior output never build the parsimony list.

The parsimony list still holds one triple per changed position. A 20,000-base insertion gives 20,000 triples for every search that crosses its edge, and [cross_key](../../packages/treetime/src/partition/marginal/sparse/placement.rs) merges them point by point.

> [!IMPORTANT]
> **Fix required.** Preserve source intervals in keys, with sparse exceptions for aligned letter differences. Keep the key compressed even when counting a local insertion directly. Keep precedence over substitutions, cancellation across edges, changes per position, masked costs and near/far splits. A gap-to-sequence span of length L still represents L differences before masking.

Test inward and outward crossings, cancellation, changed letters after reinsertion, clipped masks, disjoint and overlapping sources and several partitions. Compare all costs, starting lengths, shortlist and fitted scores with the current small-tree oracle. Widen one insertion at fixed boundaries and require no growth in point-key entries or ancestral point lookups. Report local insertion reads for composition separately.
