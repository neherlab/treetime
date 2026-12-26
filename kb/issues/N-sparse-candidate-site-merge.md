# Sparse candidate construction sorts events from ordered inputs

`CandidateSiteEvents::finish` sorts events and resolves coincident positions by slot and overwrite priority. A merge could consume substitutions and explicit sites in order. Preserve the parent and child references on substitutions and the neutral factor for missing children.

> [!IMPORTANT]
> **Investigation required.** Measure allocations and runtime separately for forward edges, binary backward combinations and large polytomies. Include the cost of ordering the inputs.

Compare resolved candidates position by position, including collisions, origins and unknowns. Check resulting likelihoods and profiles against the existing builders.

See the [implementation](../../packages/treetime/src/partition/marginal/sparse/candidate_sites.rs) and [sparse likelihood proposal](../proposals/sparse-likelihood-layout-and-arithmetic.md).
