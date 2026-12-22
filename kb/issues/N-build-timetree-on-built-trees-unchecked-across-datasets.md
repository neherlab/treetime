# `timetree --build-tree` lacks a comparison across methods and datasets

Prototype trees reached the internal error `Polytomy plan child 0 time must be finite and not older than its parent` in `timetree` deterministically. Polytomy resolution now checks the times with `fn runs_backwards()` in `packages/treetime/src/timetree/inference/result.rs`, which allows for rounding.

The dating accuracy table of [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md) dates the trees that each method built on nine datasets of `data/`, with `timetree --tree <built tree>`, and records no dating failure. These trees had TreeTime's maximum-likelihood branch lengths from a step after the build that the current binary no longer has. The WebAssembly smoke check (`packages/app-wasm/smoke.ts`) uses `flu/h3n2/20`. Separate `timetree --build-tree` runs cover `zika/86` and other datasets. For example, CMAPLE on `rsv/a/1000` gave a clock rate of 1.09e-4 against 7.53e-4 for the reference ([M-build-cmaple-rsv-tree-gives-low-clock-rate.md](M-build-cmaple-rsv-tree-gives-low-clock-rate.md)). These runs do not cover the full table.

> [!IMPORTANT]
> **Investigation required.** Run `treetime timetree --build-tree` with each method on the datasets of `data/` that have dates (at least `flu/h3n2/500`, `rsv/a/2000`, `mpox/clade-ii/2000`, `lassa/L/500`, `sc2/5100`) and record failures and the clock rates.
