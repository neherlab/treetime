# Native tree builder reports no support values

The native builder (`native-parsimony`, `native-nj`) writes a tree without any measure of how certain each placement is. UShER reports, per sample, the number of equally parsimonious placements; the branch-and-bound placement of the native builder already visits every placement at the optimal cost, so the count costs little extra ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B7).

## Location

The placement search in [`packages/treetime/src/build/placement.rs`](../../packages/treetime/src/build/placement.rs) reports no count of the placements at the optimal cost.

## Fix direction

Count the placements at the optimal cost per sample and write the counts with the tree, for example as a Newick node comment or a table output. Likelihood-based support (SPRTA-style probabilities) needs likelihood scores and is out of scope of the parsimony builder.
