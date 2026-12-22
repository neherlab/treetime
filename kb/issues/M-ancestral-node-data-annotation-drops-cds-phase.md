# The augur node data annotation of ancestral drops the CDS phase

The annotation reader stores the phase of every CDS segment, as given in the file or derived from the segment lengths (`struct Segment`, [packages/treetime-io/src/annotation/model.rs#L47-L53](../../packages/treetime-io/src/annotation/model.rs#L47-L53); decision 7 of [kb/decisions/annotation-interpretation.md](../decisions/annotation-interpretation.md)). The codon positions of the partition rules use the phase.

The annotation that ancestral writes into the augur node data (`fn cds_annotation()`, [packages/app-commands/src/commands/ancestral/aa_node_data.rs#L314](../../packages/app-commands/src/commands/ancestral/aa_node_data.rs#L314)) writes start and end for each segment and strand for the CDS, and no phase. The GFF3 specification defines the phase relative to the 5' end of each row ([spec](https://github.com/The-Sequence-Ontology/Specifications/blob/fe73505276dd324bf6a55773f3413fe2bed47af4/gff3.md#L59-L62)), so a consumer cannot recover the initial reading frame from the node data alone. Later phases follow from the first phase and the preceding segment lengths ([cds.rs#L293-L300](../../packages/treetime-io/src/annotation/cds.rs#L293-L300)). Every CDS of the bundled annotations has phase 0.

> [!IMPORTANT]
> **Investigation required.** Confirm how the public augur node data schema represents the phase of a CDS segment (`AugurNodeDataJsonAnnotationSegment` in `packages/util-augur-node-data-json/src/annotations.rs` keeps unknown keys in `other`) before choosing the output field.

## Fix direction

Write the phase of each segment into the annotation in the representation that augur and Auspice read, once the schema is confirmed.

## Validation

- A two-segment CDS whose second segment has phase 1 gives node data whose annotation carries phase 1 on that segment
- The annotations of `data/` give the same node data as before

## Related

- [kb/decisions/annotation-interpretation.md](../decisions/annotation-interpretation.md): the reader that gives the segments, their 5' to 3' order and their phases
