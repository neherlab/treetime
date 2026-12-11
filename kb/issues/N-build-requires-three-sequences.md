# Tree building requires at least three sequences

Every method stops on an alignment of fewer than three sequences (`MIN_SEQUENCES` in `packages/treetime/src/build/error.rs`). A tree of one or two samples is representable (one tip, or two tips joined at a root), and a filtered or incremental workflow can reduce a dataset to that size.

> [!IMPORTANT]
> **Decision required.** Keep the error, or return the trivial tree for one and two sequences without calling a method; check that each downstream command handles such a tree.
