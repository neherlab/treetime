# A source build without the library archives offers fewer methods with only a warning

`treetime-phylo-sys` looks for the archives of the exact `build_phylo` release (`RELEASE` in `packages/treetime-phylo-sys/build.rs`). When it does not find them, the build prints a Cargo warning and continues; the resulting TreeTime omits the missing library methods (leaving only `native-parsimony` and `native-nj` when all six library archives are absent), and missing threaded archives (`omp` for `cmaple`, `iqtree`, `fasttree`, `veryfasttree`; `pthreads` for `raxml-ng`, `raxml8`) fall back to the single-threaded archives. The official images are checked to carry every archive (`dev/prebuilt-libs-check`), but distribution packages and `cargo install` from source are not.

> [!IMPORTANT]
> **Decision required.** Keep the warning, which lets developers build without the archives, or fail the build unless a feature or variable states that the library methods are left out on purpose.
