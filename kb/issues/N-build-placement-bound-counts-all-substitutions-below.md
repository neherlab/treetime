# Placement bound counts every substitution below a node

The branch-and-bound placement prunes the subtree of $v$ when $c(v) - d(v)$ is above the best cost, so that it still visits the placements that tie with the best cost; $d(v)$ is the longest substitution path below $v$. A query can gain only at sites where it differs from the state of $v$. Substitutions at other sites can only raise its cost, yet they still loosen the bound.

## Location

`fn Mat.depth_below()` and `fn Mat.raise_depth()`: [`packages/treetime/src/build/mat.rs#L86-L107`](../../packages/treetime/src/build/mat.rs#L86-L107), used by `fn place_exhaustive()` in [`packages/treetime/src/build/placement.rs#L125-L134`](../../packages/treetime/src/build/placement.rs#L125-L134)

## Impact

The search visits the same set of nodes from any starting point. In the prototype, starting from reference nodes saved only 7 to 30% of the visits ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md)). The visit count grows with the tree and is expected to dominate at 10^5 samples. There is no measurement at that scale yet.

## Fix

Bound by the number of the query's differing sites that are substituted below $v$, for example with a per-node set or sketch of the positions substituted below it. The bound must stay valid after insertions and detachments. No test in `packages/treetime/src/build/__tests__/` compares the branch-and-bound placement with a full scan of all placements, so no test shows that a changed bound keeps the best placement.
