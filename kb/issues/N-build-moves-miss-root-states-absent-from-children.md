# Tree-builder moves miss a root state that none of the children has

The native builder represents the state of a subtree at a site by the state set of its children. A move that needs the subtree root to take a state that none of its children has is never found. matOptimize searches the full Fitch set of each node instead ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), section "Open research questions").

## Location

`fn Mat.plurality_sets()`: [`packages/treetime/src/build/mat.rs`](../../packages/treetime/src/build/mat.rs), and the SPR in [`packages/treetime/src/build/spr.rs`](../../packages/treetime/src/build/spr.rs)

> [!IMPORTANT]
> **Investigation required.** Count how many improving moves the full Fitch set finds that the state sets miss, on `sc2/4500` and `lassa/L/500`, before changing the representation.
