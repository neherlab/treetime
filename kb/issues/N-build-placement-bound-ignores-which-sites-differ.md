# Placement bound counts substitutions on a path regardless of the query

The branch-and-bound placement prunes the subtree of $v$ when $c(v) - d(v)$ is above the best cost, so that it still visits the placements that tie with the best cost; $d(v)$ bounds the number of substitutions on the longest substitution path below $v$. Detachment can leave an overestimate because `fn Mat.raise_depth()` only increases depths. A query can gain only at sites where it differs from the state of $v$. Substitutions at other sites cannot lower its cost relative to $v$, yet they still loosen the bound.

## Location

`fn Mat.depth_below()` and `fn Mat.raise_depth()`: [`packages/treetime/src/build/mat.rs#L81-L102`](../../packages/treetime/src/build/mat.rs#L81-L102), used by `fn place_exhaustive()` in [`packages/treetime/src/build/placement.rs#L23-L49`](../../packages/treetime/src/build/placement.rs#L23-L49)

## Impact

The search starts at the root. The bound can admit nodes that cannot improve the placement. In the prototype, starting from reference nodes saved only 7 to 30% of the visits ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md)).

> [!IMPORTANT]
> **Investigation required.** Measure whether node visits dominate the cost at $10^5$ samples.

## Fix

Bound by the number of the query's differing sites that are substituted below $v$, for example with a per-node set or sketch of the positions substituted below it. The bound must stay valid after insertions and detachments. No test in `packages/treetime/src/build/__tests__/` compares the branch-and-bound placement with a full scan of all placements, so no test shows that a changed bound keeps the best placement.
