# Sparse time tree merger nodes inherit the parent's site coverage

When time tree inference groups two children of a polytomy, a third child can supply the only observation at a site. The new node then counts the site as covered even though neither of its children has data there.

## Reproduction

Use the three children of `P` in [the polytomy fixture](../../packages/treetime/src/timetree/optimization/polytomy/__tests__/test_apply.rs). Start a sparse marginal reconstruction with `A=TNT`, `B=TNT` and `C=TAT`. Apply a plan that groups `A` and `B` under a new node `X` and leaves `C` under `P`. Reconcile the partition and run a marginal update. Compare the effective length of the edge from `P` to `X` with a fresh reconstruction on the resolved tree.

| Middle site at A, B, C | After reconciliation | Fresh reconstruction |
| --- | ---: | ---: |
| N, N, A | 3 | 2 |
| A, N, A | 3 | 3 |
| N, A, A | 3 | 3 |

The counts are sites. The same cases gave these results at `9015dd2` and `7a95103`.

## Cause and fix

[Time tree refinement](../../packages/treetime/src/timetree/round.rs#L173-L181) reconciles the branch model after a merger. In [the sparse partition](../../packages/treetime/src/partition/marginal/sparse/partition.rs), `fn reconcile_topology()` copies the source node's entire observation. This gives `X` the coverage of `P`, which includes evidence from `C`.

Recompute the unknown ranges from the children of each new node in postorder, preserving the resolved gaps. Check the three cases above and a plan that merges two new nodes in the same round.

> [!IMPORTANT]
> **Investigation required.** Compare transition counts and inferred dates after reconciliation and a fresh reconstruction on the same tree. The example establishes the coverage error only.
