# The option ranges of the library methods are wider than the archives accept

`--tree-builder-params` accepts the counts and rate categories of the library methods up to 2,147,483,647 (`LIBRARY_COUNT_MAX` in `packages/treetime/src/build/library_params.rs`), and any IQ-TREE `model_epsilon` in (0, 1]. The IQ-TREE shim of `binarylandia/build_phylo` (`shim/iqtree/tt_iqtree.cpp`) rejects:

- `initial_trees` and the iteration count of `stop` above 1,000,000 (`kMaxCount`)
- `+G` and `+R` rate categories above 1000
- an epsilon whose decimal text is longer than 32 characters, for example `1e-31`

## Impact

Such a value passes the config check, the schema, and the form editor, and the run fails only inside the library call, after TreeTime has read and copied the alignment.

## Fix direction

Set the ranges of the Rust parameter types to the limits of the shims, so that the schema, the form, and the config check reject the values, and give the epsilon a lower bound whose text fits.
