# Sparse ML substitution extraction sorts positions per edge

[compute_ml_subs_for_nodes](../../packages/treetime/src/partition/marginal/sparse/forward.rs) gathers Fitch substitutions, variable positions at both endpoints and fixed-profile MAP changes at both endpoints. It sorts and deduplicates these positions, skips sites excluded by endpoint masks or the child's no-data ranges, then looks up reference labels and MAP states.

An earlier single-threaded profile of sparse `ancestral` on `lassa/L/500` attributed 10.8% of CPU samples to this function. The candidate lists and reference lookups have changed since that measurement.

> [!IMPORTANT]
> **Investigation required.** Profile the current implementation. Check the order of all five inputs before trying a sorted merge. Measure the cost of merging and looking up states separately. Compare ordered substitutions with the current implementation, including sites with fixed MAP changes, masked descendants and overlapping candidates.
