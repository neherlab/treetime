# Native tree builder reports no support values

The native builder (`native-parsimony`, `native-nj`) writes a tree without any measure of how certain each placement is. UShER reports, per sample, the number of equally parsimonious placements ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B7).

## Location

The placement search already counts the placements at the optimal cost: `Placement.n_best` in [`packages/treetime/src/build/placement.rs#L78-L101`](../../packages/treetime/src/build/placement.rs#L78-L101). The count reaches only the debug log, as totals per phase: the number of samples with several best positions in the initial placement ([`packages/treetime/src/build/pipeline.rs#L248-L251`](../../packages/treetime/src/build/pipeline.rs#L248-L251)), and the number of subtrees with several best targets per refinement round ([`packages/treetime/src/build/spr.rs#L86-L89`](../../packages/treetime/src/build/spr.rs#L86-L89)).

## Fix direction

Write the count per sample with the tree, for example as a Newick node comment or a table output. The refinement rounds place subtrees again after the initial placement, and `native-nj` starts from a neighbor-joining tree without an initial placement (`fn build_mat()` in `packages/treetime/src/build/pipeline.rs`), so the output must say which placement each count belongs to. Likelihood-based support (SPRTA-style probabilities) needs likelihood scores and is out of scope of the parsimony builder.
