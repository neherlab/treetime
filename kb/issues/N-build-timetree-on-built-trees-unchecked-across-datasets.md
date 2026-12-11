# Time trees of built trees are not checked across the datasets

Prototype trees reached the internal error `Polytomy plan child 0 time must be finite and not older than its parent` in `timetree` deterministically. Polytomy resolution has since compared node times within rounding, and `timetree --build-tree` runs on `zika/86`, but no run has checked the built trees of the other datasets ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B6).

> [!IMPORTANT]
> **Investigation required.** Run `treetime timetree --build-tree` with each method on the datasets of `data/` that have dates (at least `flu/h3n2/500`, `rsv/a/2000`, `mpox/clade-ii/2000`, `lassa/L/500`, `sc2/4500`) and record failures and the clock rates.
