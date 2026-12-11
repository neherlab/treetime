# The docs promise reproducible FastTree trees with several threads

The user guide (`docs/en/guide/commands.md`, section "Parameters"), the description of the `threads` field of the `tree_build` record (`struct TreeBuildProvenance` in `packages/treetime/src/build/build_tree.rs`), and [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md) state that `native-parsimony`, `native-nj`, `cmaple`, and `fasttree` give the same tree for the same input, parameters, seed, and number of threads.

The archives of `binarylandia/build_phylo` document the opposite for FastTree: `include/tt_build.h` says that "IQ-TREE and FastTree can give another tree on each call" with more than one thread, `scripts/main` lists `fasttree` in `THREADS_CHANGE_TREE`, and its threaded checks do not assert identical trees. FastTree's parallel top-hits updates depend on the order of the threads.

## Impact

A user who reruns a FastTree build with `-j` above 1 for a pipeline, a publication, or a regression check can get another tree, against the documentation.

## Fix direction

Correct the three texts: `fasttree` gives the same tree only with one thread. Optionally measure how often two threaded runs differ on the datasets of `data/`.
