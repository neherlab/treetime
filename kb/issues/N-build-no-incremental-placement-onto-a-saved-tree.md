# Tree builder cannot add samples to a saved tree

Each build starts from scratch, also when a tree of most of the samples exists. UShER places new samples onto a saved mutation-annotated tree (MAT) and refines only around them. The placement and the local rebuilds of the native builder work on any MAT, and TreeTime reads and writes UShER MAT files, so an incremental mode needs no new format ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B8).

## Fix direction

Read the saved tree, place the samples that it lacks with the exact placement, and limit the local rebuilds to the balls that contain new samples. The command surface (a flag of `treetime build` or of `--build-tree`) is open.

> [!IMPORTANT]
> **Decision required.** Whether TreeTime offers incremental placement, and on which command. Options: a flag of `treetime build` that takes the saved tree; no incremental mode (users run UShER). Evidence: daily rebuilds of large SARS-CoV-2 and mpox trees are the use case.
