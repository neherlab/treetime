# The root of a built tree depends on the method

A built tree keeps the root that the method returns ([kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md)). The native methods root in different ways: `native-parsimony` keeps the root node of the mutation-annotated tree that it starts from the consensus of the alignment (`fn build_mat()` in `packages/treetime/src/build/pipeline.rs`), and `native-nj` roots at the node that joins the last three clusters (`fn neighbor_joining()` in `packages/treetime/src/build/nj.rs`). The libraries return unrooted searches written with some root. `timetree` reroots, but `ancestral`, `homoplasy`, and `optimize` use the root as it is, so their root sequence and the mutations placed next to the root depend on the method and possibly on the order of the input sequences.

> [!IMPORTANT]
> **Investigation required.** Check where IQ-TREE, CMAPLE, and FastTree place the root of their output, and whether it changes with the order of the input sequences; then decide whether `ancestral` and `homoplasy` reroot a built tree (for example at the midpoint or by root-to-tip regression) or keep it.
