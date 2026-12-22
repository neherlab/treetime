# Tree builder cannot add samples to a saved tree

Both native methods start from scratch, even when a tree of most of the samples exists. UShER places new samples onto a saved mutation-annotated tree (MAT). TreeTime has a UShER MAT reader and writer (`packages/util-usher-mat/src/lib.rs`). The native builder needs its own `Mat`, including a reference, edge substitutions and sample indices (`packages/treetime/src/build/mat.rs`), plus queries for the samples in local rebuilds. The proposed reuse of the file format requires a mapping between these representations ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B8).

## Fix direction

If adopted, read the saved tree, place the samples that it lacks with the exact placement, and limit the local rebuilds to the balls that contain new samples. The command surface (a flag of `treetime build` or of `--build-tree`) is open.

> [!IMPORTANT]
> **Decision required.** Whether TreeTime offers incremental placement, and on which command. Options: a saved-tree option for `treetime build` or `--build-tree`; no incremental mode (users run UShER). Evidence: daily rebuilds of large SARS-CoV-2 and mpox trees are the use case.
