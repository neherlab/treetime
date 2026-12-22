# Optimize writes engine substitutions instead of mutations derived from node sequences

`treetime optimize` writes the substitutions of the marginal reconstruction engine: at each position, the most likely parent state against the most likely child state. The `ancestral` and `timetree` commands derive their mutations from the emitted node sequences instead, so a leaf-branch mutation reports the observed tip letter ([kb/decisions/ancestral-marginal-tip-reconstruction-and-imputation.md](../decisions/ancestral-marginal-tip-reconstruction-and-imputation.md)). With imputation off, their mutations can differ from those of `optimize` for the same leaf.

## Example

A parent `C` and a tip that observes `Y` (`C` or `T`) whose posterior favors `T`:

| Command                 | Written mutation | `--divergence-units=mutations` count |
| ----------------------- | ---------------- | ------------------------------------ |
| `ancestral`, `timetree` | `C1Y`            | 0 (`C` and `Y` share `C`)            |
| `optimize`              | `C1T`            | 1                                    |

## Impact

The engine substitutions reach every `optimize` output that carries mutations: the Nexus tree, which `optimize` writes by default and which always carries the mutations in BEAST comments, the Newick tree with `--newick-annotations beast` or `nhx`, Auspice JSON, UShER MAT, and the augur node data.

## Mechanism

- `fn optimize_results()` builds the result of each alignment from `fn partition_mutations()`, which calls `ReconstructionRef::edge_mutations()` for every edge of each partition, and assembles the mutations of the partitions per alignment ([packages/treetime/src/optimize/pipeline.rs#L372-L426](../../packages/treetime/src/optimize/pipeline.rs#L372-L426))
- `fn optimize_output_maps()` passes these mutations through the unknown-mutation filter to the outputs ([packages/app-commands/src/commands/optimize/run.rs#L222-L237](../../packages/app-commands/src/commands/optimize/run.rs#L222-L237))
- `ReconstructionRef::edge_mutations()` combines dense substitutions with edge indels and uses `History::edge_mutations()` for sparse partitions ([packages/treetime/src/partition/marginal/reconstruction.rs#L328-L341](../../packages/treetime/src/partition/marginal/reconstruction.rs#L328-L341))
- The dense engine compares the argmax states of the parent and child profiles and skips non-canonical states (`fn edge_subs()` in [packages/treetime/src/partition/marginal/dense/partition.rs#L91-L122](../../packages/treetime/src/partition/marginal/dense/partition.rs#L91-L122)), so the unknown-mutation filter that optimize applies cannot remove these substitutions

## Fix direction

Derive the optimize mutations in `fn optimize_results()` through `stream_sequences()` in `packages/treetime/src/partition/marginal/reconstruction.rs`, as the `ancestral` and `timetree` commands do, so the root, the mutations and the mutation counts of all three commands come from one source and one rule. That method compares the emitted node sequences (`fn stream_sequence_mutations()` in `packages/treetime/src/seq/mutation.rs`) for dense reconstructions and derives the same result from the sparse node states without materializing the sequences (`History::stream()` in `packages/treetime/src/partition/history/output.rs`) for sparse ones.
