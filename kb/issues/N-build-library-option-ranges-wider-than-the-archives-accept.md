# The option ranges of IQ-TREE are wider than its archive accepts

`--tree-builder-params` accepts the counts of `iqtree` up to 2,147,483,647 (`LIBRARY_COUNT_MAX` in `packages/treetime/src/build/library_params/input.rs`, used in `packages/treetime/src/build/library_params/iqtree.rs`), and any `model_epsilon` in (0, 1]. The IQ-TREE shim of `binarylandia/build_phylo` (`shim/iqtree/tt_iqtree.cpp`) rejects:

- `initial_trees` and the iteration count of `stop` above 1,000,000 (`kMaxCount`)
- an epsilon whose decimal text is longer than 32 characters, for example `1e-31`

The `+G` and `+R` rate categories (`RATE_CATEGORIES_MAX` in `packages/treetime/src/build/library_params/model.rs`), the FastTree CAT categories (`FASTTREE_CATEGORIES_MAX`), and the `raxml-ng`, `raxml8`, and `veryfasttree` option ranges match the limits of their archives.

## Impact

Such a value passes the config check, the schema, and the form editor, and the run fails only inside the library call, after TreeTime has read and copied the alignment.

## Fix direction

Set the ranges of `initial_trees` and `stop.iterations` in `packages/treetime/src/build/library_params/iqtree.rs` to the 1,000,000 limit of the shim, so that the schema, the form, and the config check reject the values, and give `model_epsilon` a lower bound whose decimal text fits in 32 characters.
