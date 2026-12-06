# GFF3 reader rejects incomplete annotations that determine their CDSs

The GFF3 reader (`fn gff3_cds_read()` in `packages/treetime-io/src/gff.rs`) accepts valid GFF3 only, and stops the whole file on the first problem. It rejects annotations whose CDSs the file still determines:

- **Gene rows only**: a file without `CDS` rows is an error. 28 of the 105 distinct annotations of the Nextclade datasets have gene rows only, written for augur's default reader
- **One defective CDS**: the Nipah virus W CDS of `NC_002728.1` (1351 nucleotides) stops the whole RefSeq file
- **Phase `.`**: the mumps annotation of the Nextclade datasets writes `.` on every CDS row, although the lengths of the segments determine the phases
- **Mature peptides**: `mature_protein_region_of_CDS` rows are ignored, so partitions and translations cannot use the peptides of a polyprotein

The partitions and the translations also read the annotation in two places ([N-app-commands-cds-selection-read-in-two-places.md](N-app-commands-cds-selection-read-in-two-places.md)).

## Fix direction

Implement the annotation normalizer of [kb/proposals/annotation-interpretation.md](../proposals/annotation-interpretation.md): one model of CDSs, genes and mature peptides with a note per deduction, read by the partitions (`packages/app-commands/src/commands/shared/sequence_inputs.rs`), the translations and the augur node data (`packages/app-commands/src/commands/ancestral/aa_node_data.rs`), and the Auspice output (`packages/app-output/src/auspice.rs`, whose `gene` field the gene link fills). The details marked "(proposed)" in the proposal need approval first.

## Validation

The test list of section "Tests for the implementation" of the proposal: unit cases for each decision, the RefSeq fixtures `NC_045512.2`, `NC_003977.2`, `NC_001436.1` and `NC_002728.1` with the NCBI protein of each CDS as oracle, and every annotation in `data/` with the same CDS labels and owned sites as today.

## Related

- [M-io-gff3-cds-segment-order-wrong-across-circular-origin.md](M-io-gff3-cds-segment-order-wrong-across-circular-origin.md): decision 9 of the proposal
- [M-ancestral-node-data-annotation-drops-cds-phase.md](M-ancestral-node-data-annotation-drops-cds-phase.md): resolved by the same model
- [M-ancestral-genbank-annotation-unsupported.md](M-ancestral-genbank-annotation-unsupported.md): GenBank input, a second front end of the same normalizer
