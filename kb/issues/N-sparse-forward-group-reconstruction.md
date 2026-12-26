# Forward multiplication reconstructs the division groups

The forward edge calculation copies ranges and reconstructs factors and counts after propagation. Evaluate retaining each subtree table index and origin flag for the lifetime of the edge calculation. Keep the mapping local so posterior folding cannot invalidate a stored correspondence.

Compare forward profiles and compressed edge pairs with per-site expansion. Include substitutions, explicit positions, mixed origin and inherited intervals and disjoint spans sharing a group. Check memory on fragmented masks.

See the [implementation](../../packages/treetime/src/partition/marginal/sparse/forward.rs) and [sparse likelihood proposal](../proposals/sparse-likelihood-layout-and-arithmetic.md).
