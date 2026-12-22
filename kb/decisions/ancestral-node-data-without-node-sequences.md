# Augur node data of `ancestral` without node sequences by default

`augur ancestral` writes the reconstructed sequence of every node in the `sequence` field of its node data JSON ([kb/reports/augur-node-data-json.md](../reports/augur-node-data-json.md)). v1 `ancestral --output-node-data` leaves this field out unless `--node-data-sequences` is set. The node data keeps the branch mutations (`muts`, `aa_muts`), the root amino-acid sequences, the mask, the annotations and the root sequence in `reference`.

## Rationale

Writing the field needs the full sequence of every node in memory until the file is written, because the JSON object is serialized at the end: an `O(N L)` cost that the sparse output path otherwise avoids ([kb/issues/M-ancestral-fitch-and-optional-node-data-store-full-sequences.md](../issues/M-ancestral-fitch-and-optional-node-data-store-full-sequences.md)). On `mpox/clade-ii/2000` the collected sequences were about 870 MB of the 1.48 GB live at the peak. The reconstructed FASTA (`--output-sequences`) writes the same sequences as they are reconstructed, without holding them.

## Behavior

- `--node-data-sequences` writes the field, with the mask applied and, when the ambiguity report reaches the node data, its codes. The report of a leaf does not depend on `--include-leaves`, which selects the leaves of the FASTA output only
- `--ambiguity-outputs node-data` reports ambiguity only in these sequences, so it requires `--node-data-sequences`; without the list of outputs, the report reaches the outputs that carry sequences
- The code: `struct AncestralSeqSink` in [packages/app-commands/src/commands/ancestral/run.rs](../../packages/app-commands/src/commands/ancestral/run.rs) collects the sequences only with the flag, and `fn build_augur_node_data_ancestral()` in [packages/app-output/src/augur_node_data_ancestral.rs](../../packages/app-output/src/augur_node_data_ancestral.rs) writes the field only when it has them

## Replay from `reference` and `muts`

The root sequence in `reference` and the `muts` along the path from the root give the sequence of a node, with three exceptions:

- Masked sites: the node sequences write `N` there, `muts` leave them out, and `reference` holds the unmasked root state
- Sites where a leaf has no data: the leaf sequence has `N` there unless `--impute-missing-data` imputes the site, and `muts` list the change to `N` only with `--report-ambiguous`
- Codes of the ambiguity report: only the node sequences carry them

The test `test_augur_node_data_ancestral_leaves_out_node_sequences_by_default` rebuilds every node sequence from `reference` and the `muts` along the path from the root and compares them with the sequences that `--node-data-sequences` writes, on an alignment without masked sites and missing data.

## Augur commands that read node sequences

Checked against the augur source at commit `78ecaed` (`.repos/augur`):

- `augur export v2` reads the root sequence from `reference` and the branch mutations from `muts`, and ignores the `sequence` field (`augur/export_v2.py`)
- `augur translate` stops with an error when a node of the tree has no `sequence` (`sequences_json()` in `augur/translate.py`)
- `augur clades` reads the `sequence` of the root, not `reference`; without it, it warns that clades defined by states of the root may be assigned wrongly (`get_reference_sequence_from_root_node()` in `augur/clades.py`)
- `augur export v1 --output-sequence` without reference files reads the `sequence` and `aa_sequences` of the root (`augur/export_v1.py`)

Pipelines that run `augur translate` or `augur clades` on this file set `--node-data-sequences`.
