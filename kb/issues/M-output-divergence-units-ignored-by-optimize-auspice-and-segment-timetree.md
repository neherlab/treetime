# `--divergence-units mutations` has no effect on the Auspice outputs of optimize and of timetree on segment trees

The help of `--divergence-units` says that it sets the units of the divergence values in the augur node data and the Auspice outputs ([packages/app-commands/src/commands/shared/branch_lengths.rs#L25-L32](../../packages/app-commands/src/commands/shared/branch_lengths.rs#L25-L32)). With `mutations`, three outputs keep the divergence in substitutions per site, and the run gives no warning:

- **`timetree` on segment trees**: `fn run_timetree_estimation()` returns into the segment path before it reads the setting ([packages/app-commands/src/commands/timetree/run.rs#L59-L61](../../packages/app-commands/src/commands/timetree/run.rs#L59-L61)). The segment path sets `Divergence::CumulativeBranchLength` ([packages/app-commands/src/commands/timetree/segments.rs#L203-L208](../../packages/app-commands/src/commands/timetree/segments.rs#L203-L208)) and never reads `mutation_units`. On `data/toy/reassortment/timetree.yaml`, `timetree.1.auspice.json` is byte-identical for `mutations-per-site` and `mutations`: node `X` has `div` 0.00397 with 3 mutations on its path
- **`optimize` on segment trees**: on `data/toy/reassortment/optimize.yaml` with `--output-selection all`, the `optimize.<n>.auspice.json` files are identical for both units
- **`optimize` on one tree**: on `data/ebola/20`, `optimize.auspice.json` is identical for both units, and only `optimize.node-data.json` changes. `fn write_optimize_trees()` sets `Divergence::CumulativeBranchLength` for every tree output ([packages/app-commands/src/commands/optimize/run.rs#L184-L193](../../packages/app-commands/src/commands/optimize/run.rs#L184-L193)) and passes the mutation counts only to the node data ([packages/app-commands/src/commands/optimize/run.rs#L141-L170](../../packages/app-commands/src/commands/optimize/run.rs#L141-L170))

`timetree` on one tree applies the setting to its Auspice output: `fn mutation_divergences()` sums the mutation counts from the root, and the output uses them as `Divergence::Values` ([packages/app-commands/src/commands/timetree/run.rs#L375-L396](../../packages/app-commands/src/commands/timetree/run.rs#L375-L396), [packages/app-commands/src/commands/timetree/run.rs#L433-L441](../../packages/app-commands/src/commands/timetree/run.rs#L433-L441)).

## Fix direction

Build the divergence of the Auspice outputs of `optimize` and of the segment path of `timetree` from the mutation counts when the setting is `mutations`, through the same mechanism as `timetree` on one tree. The segment path of `timetree` receives the mutation counts of each segment in `edge_mutation_counts` of `struct AlignmentSequences` ([packages/treetime/src/partition/result.rs#L108](../../packages/treetime/src/partition/result.rs#L108)) and drops them: `struct SegmentMaps` ([packages/app-commands/src/commands/timetree/segments.rs#L233-L236](../../packages/app-commands/src/commands/timetree/segments.rs#L233-L236)) keeps only the root sequence and the edge mutations.

## Validation

- For each of the three outputs, the Auspice `div` of a node equals the number of state-changing substitutions on its path from the root with `mutations`, and the cumulative branch length with `mutations-per-site`

## Affected code

- `packages/app-commands/src/commands/optimize/run.rs`: `fn write_optimize_trees()`
- `packages/app-commands/src/commands/timetree/segments.rs`: the Auspice outputs of the segment path
- `packages/app-commands/src/commands/timetree/run.rs`: `fn mutation_divergences()`, the mechanism of the path on one tree
