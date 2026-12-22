# The root of a built tree depends on the method

A built tree keeps the root that the method returns ([kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md)). The native methods root in different ways: `native-parsimony` starts with a mutation-annotated tree rooted at the alignment consensus (`fn build_mat()` in `packages/treetime/src/build/pipeline.rs`), and `native-nj` starts with a root at the node that joins the last three clusters (`fn neighbor_joining()` in `packages/treetime/src/build/nj.rs`). After refinement, `fn mat_to_tree()` removes a root with just one child. The libraries return unrooted searches written with some root, except when `outgroup` is set on `raxml-ng` or `raxml8` (`raxml8` ignores `outgroup` in `experimental-e`, `experimental-f`, and when `final_optimization` is `false`). `timetree` reroots, but `ancestral` and `homoplasy` use the returned root, as does `optimize` unless given `--reroot` or `--outgroup`, so their root sequence and the mutations placed next to the root depend on the method and possibly on the order of the input sequences.

> [!IMPORTANT]
> **Investigation required.** Check where IQ-TREE, CMAPLE, FastTree, VeryFastTree, RAxML-NG (without `outgroup`), and RAxML 8 (without `outgroup`) place the root of their output, and whether it changes with the order of the input sequences.

> [!IMPORTANT]
> **Decision required.** Decide whether `ancestral` and `homoplasy` reroot a built tree (for example at the midpoint or by root-to-tip regression) or keep it.
