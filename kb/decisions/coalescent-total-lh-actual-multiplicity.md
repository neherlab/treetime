# Coalescent total LH uses actual multiplicity instead of fixed 2

v1 counts $m_v - 1$ mergers at an internal node with $m_v$ children. The expected complete-data log-likelihood is $-\sum_i (I_i/T_{c,i} + M_i \ln T_{c,i})$, where $M_i$ is the expected number of mergers in segment $i$. v0 uses the default multiplicity of 2 for every edge in the total log-likelihood.

**Type**: Bug fix (v0 erratum correction).

**v0 location**: `Coalescent.total_LH()` at `packages/legacy/treetime/treetime/merger_models.py#L252-L257`. Calls `self.cost(node.time_before_present, node.branch_length)` without passing `multiplicity`, getting the default `multiplicity=2.0`.

**v1 location**: `LineageExpectation::from_survivals()` at `packages/treetime/src/coalescent/mean_field.rs#L339-L355` gives each node the weight $1 - m_v$ from its child count `node.outbound().len()` (line 346), so a node with $m_v$ children counts $m_v - 1$ mergers. `LineageExpectation::segment_statistics()` at `packages/treetime/src/coalescent/mean_field.rs#L484-L518` sums these merger counts per skyline segment.

**v0 erratum**: [kb/v0-errata/coalescent-total-lh-fixed-multiplicity.md](../v0-errata/coalescent-total-lh-fixed-multiplicity.md).

## Background

The v0 per-edge coalescent cost distributes the merger rate credit across the edges entering a parent node:

```
cost = I(t_merger) - I(t_node) - log(λ(t_merger)) * (m-1)/m
```

where m is the number of children at the parent (merger) node. For binary trees (m=2 everywhere), `(m-1)/m = 0.5`. For polytomies, the correct value depends on the parent's child count. v0's `node_contribution()` at `packages/legacy/treetime/treetime/merger_models.py#L239-L250` correctly uses `multiplicity = len(node.clades)` (parent's child count) for the backward pass inference. `total_LH()` omits the parameter and gets the default 2.0.

## Impact

- Zero impact on fully resolved binary trees (m=2 for all edges)
- For trees with unresolved polytomies: v0 underweights the merger rate credit at polytomy nodes. v1 uses the correct parent-based multiplicity.
- The backward pass inference is unaffected (both v0 and v1 use correct per-node multiplicity there)

## Affected code paths

- `CoalescentTimescale::expected_log_likelihood()` at `packages/treetime/src/timetree/coalescent_timescale.rs#L143-L156` - expected coalescent likelihood in the iteration log
- `optimize_skyline()` at `packages/treetime/src/coalescent/skyline.rs#L15` - Tc optimization objective
- Both use the merger counts of `LineageExpectation::segment_statistics()` in `expected_log_likelihood()` at `packages/treetime/src/coalescent/skyline.rs#L94`
- `CoalescentPrior::node_contribution()` at `packages/treetime/src/coalescent/mean_field.rs#L114` takes the child count `n_children` for the per-node factor of the backward pass
