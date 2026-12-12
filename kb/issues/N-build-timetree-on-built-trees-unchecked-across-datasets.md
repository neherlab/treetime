# Time trees of built trees are not checked across the datasets with `--build-tree`

Prototype trees reached the internal error `Polytomy plan child 0 time must be finite and not older than its parent` in `timetree` deterministically. Polytomy resolution has since compared node times within rounding ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B6).

The dating accuracy table of [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md) dates the trees that each method built on nine datasets of `data/`, with `timetree --tree <built tree>`, and records no dating failure. These trees had TreeTime's maximum-likelihood branch lengths from a step after the build that the current binary no longer has. `timetree --build-tree` itself runs on `zika/86`, but no run has checked it on the other datasets, where the built tree keeps the branch lengths of its method.

> [!IMPORTANT]
> **Investigation required.** Run `treetime timetree --build-tree` with each method on the datasets of `data/` that have dates (at least `flu/h3n2/500`, `rsv/a/2000`, `mpox/clade-ii/2000`, `lassa/L/500`, `sc2/5100`) and record failures and the clock rates.
