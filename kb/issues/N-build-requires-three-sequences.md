# Tree building requires at least three sequences

Every method stops on an alignment of fewer than three sequences (`MIN_SEQUENCES` in `packages/treetime/src/build/error.rs`). `raxml-ng` and `raxml8` also require at least four sequences inside the library: a three-sequence alignment passes TreeTime's check and fails inside `raxml-ng` (`"Your alignment contains less than 4 sequences!"`) and `raxml8` (`"TOO FEW SPECIES (RAxML 8 needs at least 4 sequences)"`), while `native-parsimony`, `native-nj`, `cmaple`, `iqtree`, `fasttree`, and `veryfasttree` accept three sequences. A tree of one or two samples is representable (one tip, or two tips joined at a root), and a filtered or incremental workflow can reduce a dataset to that size.

> [!IMPORTANT]
> **Decision required.** Keep the error, or return the trivial tree for one and two sequences without calling a method (and decide whether three sequences on `raxml-ng` and `raxml8` stay an error or return a three-tip star); check that each downstream command handles such a tree.
