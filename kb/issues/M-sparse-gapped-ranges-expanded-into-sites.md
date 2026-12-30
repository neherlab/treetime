# Overlapping insertions with different letters expand into explicit rows

Gapped ranges with data below are now keyed by likelihood letters and stay ranged. See the [insertion report](../reports/2026-12-30-sparse-insertion-expansion.md#implementation). [PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) reads each node through deletions, then through the nearest insertion source below, then through the nearest sourced ancestor. [ReadThrough](../../packages/treetime/src/partition/marginal/sparse/vertex.rs) counts the affected ranges from that reading. Identical insertions on either side of the root give zero explicit edge rows, and the paired rooting test checks it.

One case remains. When two children supply the same positions with different letters, the parent keeps one source. The other edge records every differing position as an explicit change, like a substitution. In the paired fixture with one insertion all `A` and the other all `T`, rooting at Y gives 180 and 1,800 explicit edge rows at lengths 20 and 200. The run is a single repeated joint pattern.

> [!IMPORTANT]
> **Fix required.** Represent a run of differences between two sources as a ranged pairing of letters, not as one change per position. Keep it local to the edge where the sources meet. Keep precedence over substitutions inside the run.

Widen the conflicting run at a fixed number of events and require no growth in explicit rows or per-position change entries. Compare likelihoods, posteriors and candidate scores with dense under both rootings.

Ebola's single-base gap runs now give many small ranged tables. On the 362-tip tree the first search round takes about 1.8 s against 1.2 s before. Defer a singleton exception until a histogram of occupied positions per table in the walk separates true singletons from fragmented, multi-range profiles.
