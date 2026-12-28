# The variable-site count allocates a vector per alignment column

`fn is_variable_column()` in `packages/treetime/src/partition/variable_sites.rs` collects the state sets of tips with a character other than a gap or the unknown symbol of a column into a `Vec` and then intersects them with `StateSet::from_intersection()`. Each nonempty collection allocates space for up to one entry per tip, and the intersection runs over all tips also when the first two tips already have no common state.

The count runs per partition in the run log for alignments without precomputed variable columns (`fn log_partitions()` in `packages/app-commands/src/commands/shared/partition.rs`), and for the alignments of a draft with equal sequence lengths and available tree tips in the input check of the web app (`checkInputs` of the WebAssembly module).

> [!IMPORTANT]
> **Investigation required.** No run measured the cost. Measure the count on `data/sc2/5100` in the CLI and in the WebAssembly back end before a change.

## Fix direction

Fold the intersection over the tips with one state set as the accumulator, and stop at the first tip that makes it empty. Keep columns with only gaps or unknowns non-variable.
