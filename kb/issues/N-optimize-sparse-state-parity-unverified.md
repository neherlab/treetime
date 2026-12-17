# Sparse branch optimization state parity lacks a coefficient oracle

> [!IMPORTANT]
> **Investigation required.** No failing fixture shows that the stored sparse reference state is stale. Construct the dense-versus-sparse coefficient oracle listed under "Investigation required" and trace any divergence to its root cause.

## Summary

Sparse and dense branch optimization have no coefficient-level oracle proving that their compressed state selection remains equivalent after marginal updates. `VarPos.state` is the exact sparse reference state and cannot be replaced independently with a posterior MAP state.

## Current coverage

[visit_edge_profiles](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) supplies the profile pairs and multiplicities to [get_coefficients](../../packages/treetime/src/partition/optimize/sparse.rs). Fitch substitutions supply both labels at changed sites. Elsewhere the explicit profile supplies a reference label when the other side needs a fixed profile. The coefficient builder merges identical coefficient vectors by bit pattern.

[Missing-data tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_missing_data.rs) compare dense and sparse changes in the objective on every edge at several lengths. [Path tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_prop_path_states.rs) compare sparse lookups with reconstructed sequences. Neither comparison identifies which coefficient differs after repeated updates.

## Investigation required

- Compare per-site coefficients before grouping, then verify the [group multiplicities](N-sparse-fixed-pairs-pair-groups-by-first-range.md) and optimised edge lengths after repeated marginal updates. Account for the [fold tolerance](../decisions/sparse-fold-relative-tolerance.md).
- Include explicit variable profiles, fixed rows, gaps, unknowns, and changed MAP assignments.
- Trace the first divergence to the representation component that is stale.
- If stale compression is confirmed, specify how all coupled compressed state is rebuilt atomically.

Implementation waits until the coefficient oracle reproduces a defect and identifies its root cause.
