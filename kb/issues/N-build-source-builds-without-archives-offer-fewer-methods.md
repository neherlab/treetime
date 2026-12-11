# A source build without the library archives offers fewer methods with only a warning

`treetime-phylo-sys` looks for the archives of the exact `build_phylo` release (`RELEASE` in `packages/treetime-phylo-sys/build.rs`). When it does not find them, the build prints a Cargo warning and continues; the resulting TreeTime offers only `native-parsimony` and `native-nj`, and OpenMP archives fall back to the archives without threads. The official images are checked to carry every archive (`dev/prebuilt-libs-check`), but distribution packages and `cargo install` from source are not.

> [!IMPORTANT]
> **Decision required.** Keep the warning, which lets developers build without the archives, or fail the build unless a feature or variable states that the library methods are left out on purpose.
