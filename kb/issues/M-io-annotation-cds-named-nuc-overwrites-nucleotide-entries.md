# A CDS named `nuc` replaces the nucleotide entries of the outputs

The outputs key the nucleotide sequence and the nucleotide annotation with `nuc`, and the amino-acid entries with the CDS names. The annotation reader accepts `nuc` as a CDS name: `fn draft_labels()` checks only that a name exists and is unique ([packages/treetime-io/src/annotation/cds.rs#L104-L138](../../packages/treetime-io/src/annotation/cds.rs#L104-L138)). The writers then extend the `nuc` entries with the CDS entries:

- **augur node data**: `reference` starts with the nucleotide root sequence under `nuc` and is extended with the CDS references, and the CDS annotations go into the same object as the `nuc` annotation ([packages/app-output/src/augur_node_data_ancestral.rs#L88-L104](../../packages/app-output/src/augur_node_data_ancestral.rs#L88-L104))
- **Auspice**: `root_sequence` starts with the nucleotide sequence under `nuc` and is extended with the root amino-acid sequences ([packages/app-output/src/auspice.rs#L164-L170](../../packages/app-output/src/auspice.rs#L164-L170)). `fn genome_annotations()` then takes the end of the `nuc` annotation from the length of this replaced sequence ([packages/app-output/src/auspice.rs#L181-L205](../../packages/app-output/src/auspice.rs#L181-L205))

Reproduced with tree `((A,B)X,C)R`, a 9-base alignment, a GFF3 gene row 1..9 with `Name=nuc`, and translations `MKF`, `MKF`, `MQF`. The run exits 0. The node data `reference` is `{"nuc":"MKF"}`, its `nuc` annotation is the CDS entry, and the Auspice `root_sequence.nuc` is `MKF`. Both JSON files hold a duplicate `nuc` key. A CDS row with `Name=nuc` gives the same result.

The augur annotation schema excludes the name: its CDS keys match `^(?!nuc$)[a-zA-Z0-9*_.()-]+$` ([schema-annotations.json#L31](https://github.com/nextstrain/augur/blob/0dc610704848c3a472f7715a1161277ef9b625a4/augur/data/schema-annotations.json#L31)).

## Fix direction

Reject a CDS named `nuc` where the annotation is read, with a message that names the reserved name and the row, so that every command and output gets the check.

## Affected code

- `packages/treetime-io/src/annotation/cds.rs`: `fn draft_labels()`
- `packages/app-output/src/augur_node_data_ancestral.rs`, `packages/app-output/src/auspice.rs`: the writers that merge the CDS entries into the `nuc` entries
