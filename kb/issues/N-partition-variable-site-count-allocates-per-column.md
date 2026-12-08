# The variable-site count allocates a vector per alignment column

`fn is_variable_column()` in `packages/treetime/src/partition/variable_sites.rs` collects the state sets of all tips of a column into a `Vec` and then intersects them with `StateSet::from_intersection()`. Every column costs one heap allocation of up to one entry per tip, and the intersection runs over all tips also when the first two tips already have no common state.

The count runs once per alignment in the run log of every command that fits models (`fn log_partitions()` in `packages/app-commands/src/commands/shared/partition.rs`), and once per uploaded alignment in `/api/check-inputs` of the web app, also in the WebAssembly back end. On `data/sc2/4500` (4500 tips, 29903 columns) this is about 30,000 allocations of up to 4500 entries.

> [!IMPORTANT]
> **Investigation required.** No run measured the cost. Measure the count on `data/sc2/4500` in the CLI and in the WebAssembly back end before a change.

## Fix direction

Fold the intersection over the tips with one state set as the accumulator, and stop at the first tip that makes it empty.
