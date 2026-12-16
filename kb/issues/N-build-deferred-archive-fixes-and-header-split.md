# Fixes of the CMAPLE, IQ-TREE, and FastTree archives wait for the next release

The release `phylo-1-2026-12-10_16-59-31` of `binarylandia/build_phylo` keeps its CMAPLE, IQ-TREE, and FastTree archives byte for byte, so the fixes below wait for the next new release. The "Known limits" of the `build_phylo` README describe all but the fixed model values. Paths refer to `build_phylo` unless they start with `packages/`.

## IQ-TREE

- **Notices**: `share/doc` of the IQ-TREE archives lacks the disclaimer of `sprng/lcg64.c` and the additional terms in the header of `lbfgsb/lbfgsb_new.cpp` (GPL-3.0-only with clause 7 terms), which apply to every program that links the archives. Fix: install both texts with the other notices
- **SPRNG null stream**: when SPRNG fails to allocate its random stream (`init_rng()` returns `NULL`), `init_random()` keeps the null stream, and the next random draw or the cleanup of the call dereferences it. The program ends instead of returning `TT_STATUS_OUT_OF_MEMORY`. Fix: check the stream after `init_random()` and return the status
- **Fixed model values**: the IQ-TREE shim accepts only `<base>[+F][+I][+G<n>|+R<n>]` (`model_of()` in `shim/iqtree/tt_iqtree.cpp#L184-L214`) and the options `-ninit`, `-n`, `--epsilon`, `--polytomy` (`kAllowedOptions`, `#L72-L77`). It rejects fixed rates and frequencies (`GTR{...}`, `+F{...}`), ML-estimated frequencies (`+FO`), fixed gamma shapes (`+G4{...}`), and `--gamma-median`, so `IqtreeModel` of TreeTime emits only the accepted form. Fix: accept these forms in the shim, with checks of the numbers, then add the fields to `IqtreeModel`; RAxML-NG offers the same choices in `RaxmlNgModel` (fixed values, `estimated` frequencies, `gamma.mode: median`)

## FastTree

- **`ftStop` data race**: the stop flag `ftStop` of `patches/fasttree/0006-parallel-region-errors.patch` is a `volatile int` that threads write inside the critical section `FastTreeStop` but read outside it. When one thread stops the call (an error or a cancel) while others run, the access is a data race. Fix: read and write the flag with atomic operations and keep the first error
- **Empty tree after trimming**: the shim trims the returned tree and then reads its last character without a check that the trimmed text is not empty (`shim/fasttree/tt_fasttree.cpp#L320-L321`), so a result of only whitespace reads past the end of an empty string. Fix: check the trimmed text and return `TT_STATUS_INTERNAL`

## Header split

`include/tt_build.h` declares the request and result types of every archive and also the entry points of CMAPLE, IQ-TREE, and FastTree (`tt_cmaple_build()`, `tt_iqtree_build()`, `tt_fasttree_build()` and their `*_free_result()`, `#L176-L184`). RAxML-NG, RAxML 8, and VeryFastTree each have their own header (`include/tt_raxmlng.h`, `include/tt_raxml8.h`, `include/tt_veryfasttree.h`) with their options, limits, and cancel points, because `tt_build.h` stays byte for byte as in the published release. Fix: move the three declarations into `tt_cmaple.h`, `tt_iqtree.h`, and `tt_fasttree.h` with the same content per library, and update the bindings in `packages/treetime-phylo-sys`.
