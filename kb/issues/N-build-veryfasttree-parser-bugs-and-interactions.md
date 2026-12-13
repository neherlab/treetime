# `veryfasttree` inherits parser defects of VeryFastTree and passes option combinations that it ignores

The VeryFastTree archives of `binarylandia/build_phylo` read the option tokens with the parser of the VeryFastTree program, `cli()` in `main.cpp` (CLI11 1.7.1), so the parser defects of VeryFastTree 4.0.5 reach the `veryfasttree` method of TreeTime. `--tree-builder-params` checks each field alone (`packages/treetime/src/build/library_params/veryfasttree.rs`). Line numbers below refer to VeryFastTree `518a3b5` (tag `v4.0.5`).

> [!IMPORTANT]
> **Decision required.** Two linked questions:
>
> - **Parser**: keep the parser of VeryFastTree, or give the shim its own parser that sets `Options` directly. Keeping it matches the program, defects included, and needs no upkeep when VeryFastTree changes its options. An own parser fixes `close`, `refresh`, and `gtr_frequencies` below, but makes the archive differ from the program and needs a review at each version bump
> - **Combinations**: pass the fields as given and state each interaction in the doc comment of the field (the current rule: single-field checks only), reject the combinations below before the alignment is read (exit status 2), or log a warning that names the field without effect

## Parser defects that reach TreeTime

The shim starts from `Options` with the GTR rates at 1 and the frequencies at 0.25 (upstream leaves them uninitialized), checks each number, then calls `cli()`. These defects of `cli()` remain:

- **`close` always fails**: the check of `-close` (`main.cpp#L376-L385`) reads `options.tophitsClose` before CLI11 stores the new value. The old value is the default -1 (`src/Options.h#L23`), so every value fails with "-close argument must be between 0 and 1". The doc comment of `close` states it
- **`refresh` is not checked**: the check of `-refresh` (`main.cpp#L387-L399`) reads the old value 0.8, so any value passes unless the top-hits heuristic is off. The effect of a value outside (0, 1) on the search is not checked
- **`gtr_frequencies` sums the rates**: the `-gtrfreq` callback (`main.cpp#L251-L268`) adds `options.gtrrates[i]` in place of the frequencies, fails unless that sum is within 0.01 of 1, and divides the frequencies by it. CLI11 runs the callbacks in definition order, so `-gtrrates` (`#L240`) sets the rates first

### GTR combinations

| Fields given                      | Result in the archive                                                                                                                      |
| --------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| `model: gtr` only                 | VeryFastTree estimates the rates and the frequencies in the ML stage (`setMLGtr(nullptr)`, `src/VeryFastTreeImpl.tcc#L299-L302`)           |
| `gtr_rates` only                  | fixed rates and fixed frequencies of 0.25 (`createGTR()` at `#L106-L107`; no ML estimate, because `resetGtr` is false at `#L261`)          |
| `gtr_frequencies` only            | rejected with "values do not sum to 1": the rates start at 1 and sum to 4                                                                  |
| `gtr_rates` and `gtr_frequencies` | accepted only when the rates A-C, A-G, A-T, C-G sum to 1 within 0.01; the frequencies are divided by that sum; rates and frequencies fixed |

`gtr_rates` or `gtr_frequencies` with `model: jc` runs GTR, because both options set the GTR model (`main.cpp#L241`, `#L252`), while `tree_build` records `jc`. The doc comment of `gtr_frequencies` ("Default: the frequencies are optimized") is wrong when `gtr_rates` is given: the frequencies stay at 0.25.

## Thread fields without effect

- **`second_level` with more than 1 thread**: VeryFastTree turns the second-level top hits off and logs a warning (`src/VeryFastTree.cpp#L87-L91`). The doc comment states it
- **`threads_level` and `partitioning_window` with 1 thread**: every level check and every call of `treePartitioning()`, the only reader of the window (`src/NeighbourJoining.tcc#L5649`), requires `options.threads > 1` (`#L2679`, `#L3212`, `#L3483`, `#L3517`, `#L5083`, `#L5176`, `#L6108`, `#L6342`, `#L6576`, `#L6609`, `#L6763`, `#L6816`)

## Thread level 4

At thread level 4, `SPR()` of upstream VeryFastTree runs a parallel pass over the subtrees of a tree partition, but it traverses `child[s]`, where `s` is the slot index, in place of `child[subtrees[s]]` (`src/NeighbourJoining.tcc#L6355-L6368`). While the partition has fewer slots than sequences, node `s` is a leaf and the pass does no work, and the serial traversal after it runs the whole round. With more slots than sequences (the padding of a small tree), the threads run SPR moves on overlapping subtrees at the same time. The intended pass has never run upstream.

`patches/veryfasttree/0015-level4-spr-pass.patch` of `build_phylo` leaves the pass out, so level 4 runs SPR like level 3; the archive header says so. A probe before the patch (OpenMP archive, 4 threads, `data/flu/h3n2/500`, default preset, one run on a loaded host) gave the same tree and log-likelihood (-13128.807) at levels 3 and 4, also equal to the upstream tree of level 4. The doc comment of `threads_level` does not say that 4 runs like 3.

## Upstream defects that only the program has

The archive removes these defects, so they do not reach TreeTime. The shim initializes `Options`, and each patch in `patches/veryfasttree/` of `build_phylo` names its defect and says "Upstream: not submitted":

- Uninitialized `gtrrates`, `gtrfreq`, and `diskComputing` in `Options` (`src/Options.h#L86-L106`), which the shim sets: `-gtrrates` without `-gtrfreq` builds the GTR matrix from undefined frequencies (the upstream program did not end within 27 min on `data/zika/86`)
- The parallel SPR pass of thread level 4 (above, patch 0015)
- The uninitialized `DistanceMatrix::setted` flag (patch 0010), the `-1` padding of `treePartitioning()` with `-slow` (patch 0011), the overflow of `options.spr + 1` (patch 0012), data races on shared results and on the debug counters (patches 0013, 0018), ties of joins decided by thread timing (patch 0014), floating-point sums in thread arrival order in the deterministic mode (patch 0016), and the overflow of the top-hit list size (patch 0017)

`-seed` of upstream VeryFastTree has no effect: nothing calls `ran_start()` with it, and the generator seeds itself with 314159 (`src/Knuth.cpp#L97-L100`). The archive resets the generator per call (patch 0008) and ignores the request seed, so the seed of `tree_build` has no influence on a `veryfasttree` tree.

## Fix direction

- Report the defects of `cli()` and the program defects above to VeryFastTree upstream (none submitted)
- Whatever the decision above, correct the doc comments of `gtr_frequencies` (the frequencies stay at 0.25 with `gtr_rates`) and `threads_level` (4 runs like 3)
