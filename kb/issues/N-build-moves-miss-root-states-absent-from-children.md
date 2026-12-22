# SPR scoring omits root states absent from the assigned child states

For an internal subtree, the native builder scores SPR placements with the plurality of the assigned child states at each site. A child can have other equally parsimonious states. The proposed comparison is with the full Fitch sets attributed to matOptimize ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), section "Open research questions").

## Location

`fn Mat.plurality_sets()`: [`packages/treetime/src/build/mat.rs#L258-L285`](../../packages/treetime/src/build/mat.rs#L258-L285), which builds the set of a site from the states of the children only, and the SPR in [`packages/treetime/src/build/spr.rs`](../../packages/treetime/src/build/spr.rs)

> [!IMPORTANT]
> **Investigation required.** Verify the matOptimize comparison and count improving moves missed by the plurality of assigned states on `sc2/5100` and `lassa/L/500`, before changing the representation.
