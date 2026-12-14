# Augur node data of `ancestral` without node sequences by default

`augur ancestral` writes the reconstructed sequence of every node in the `sequence` field of its node data JSON ([kb/reports/augur-node-data-json.md](../reports/augur-node-data-json.md)). v1 `ancestral --output-node-data` leaves this field out unless `--node-data-sequences` is set. The node data keeps the branch mutations (`muts`, `aa_muts`), the root amino-acid sequences, the mask, the annotations and the root sequence in `reference`, from which the sequence of every node follows.

## Rationale

Writing the field needs the full sequence of every node in memory until the file is written, because the JSON object is serialized at the end: an `O(N L)` cost that the sparse reconstruction otherwise avoids ([kb/issues/M-ancestral-sparse-stores-a-full-sequence-per-node.md](../issues/M-ancestral-sparse-stores-a-full-sequence-per-node.md)). On `mpox/clade-ii/2000` the collected sequences were about 870 MB of the 1.48 GB live at the peak. The reconstructed FASTA (`--output-sequences`) writes the same sequences as they are reconstructed, without holding them.

## Behavior

- `--node-data-sequences` writes the field as before, with the mask applied and, when the ambiguity report reaches the node data, its codes
- `--ambiguity-outputs node-data` reports ambiguity only in these sequences, so it requires `--node-data-sequences`; without the list of outputs, the report reaches the outputs that carry sequences
- The code: `struct AncestralSeqSink` in [packages/app-commands/src/commands/ancestral/run.rs](../../packages/app-commands/src/commands/ancestral/run.rs) collects the sequences only with the flag, and `fn build_augur_node_data_ancestral()` in [packages/app-output/src/augur_node_data_ancestral.rs](../../packages/app-output/src/augur_node_data_ancestral.rs) writes the field only when it has them

The test `test_augur_node_data_ancestral_leaves_out_node_sequences_by_default` rebuilds every node sequence from `reference` and the `muts` along the path from the root and compares them with the sequences that `--node-data-sequences` writes.

> [!IMPORTANT]
> **Investigation required.** Not checked against augur, which the development container does not have: `augur export v2` builds the root sequence from `reference` and the branch mutations from `muts`; whether other augur commands that take the ancestral node data (for example `augur translate` in older versions) read the node `sequence` field is open. Pipelines that need it set `--node-data-sequences`.
