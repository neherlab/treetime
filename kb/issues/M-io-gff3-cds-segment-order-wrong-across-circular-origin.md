# GFF3 CDS segments are out of order for a CDS across the origin of a circular genome

The GFF3 reader joins the `CDS` rows that share an `ID` into one CDS, sorts its segments by coordinate, and reverses them for the minus strand (`fn assemble_feature()`, [packages/treetime-io/src/gff.rs#L280-L301](../../packages/treetime-io/src/gff.rs#L280-L301)). This gives the biological 5' to 3' order for every CDS that does not wrap.

A CDS that crosses the origin of a circular genome (a plasmid, a mitochondrion, a circular virus) has a segment at the end of the sequence and a segment at its start. GFF3 writes such a CDS either as two rows that end at the last site and start at site 1, or as one row whose end exceeds the landmark length ([GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/fe73505276dd324bf6a55773f3413fe2bed47af4/gff3.md?plain=1), "Circular genomes"). For the two-row form, the sort puts the segment at site 1 first on the forward strand, so the codons of the CDS start in the wrong segment. Nextclade keeps the segments in file order and wraps circular genomes ([cds.rs#L46-L90](https://github.com/nextstrain/nextclade/blob/6190424cf8014d999fccf59d049c2c78a8bc28bb/packages/nextclade/src/gene/cds.rs#L46-L90)).

The partition schemes (`--partition-by codon-positions`) take the codon position of each site from the phase of its own segment, so their codon positions stay correct for any segment order. The translations of ancestral (`--translations`) and the segments of the augur node data annotation read the segments in the stored order.

The reader behavior is decided by decision 9 of [kb/proposals/annotation-interpretation.md](../proposals/annotation-interpretation.md): on a sequence with `Is_circular=true`, the reader detects the wrap in both GFF3 forms and orders the segments 5' to 3' across the origin; on any other sequence, a row past the sequence end rejects its CDS, and rows at both ends read in coordinate order. The RefSeq record of hepatitis B virus (`NC_003977.2`, 3182 sites, `Is_circular=true`) writes three CDSs as one row past the sequence end (2309..4807, 2850..4019, 3174..4019); built this way, their proteins equal the GenBank `/translation` of the record.

## Fix direction

On a landmark with `Is_circular=true`, detect the wrap from a segment that ends at the landmark end next to a segment that starts at site 1, or from a row that ends past the landmark length, and order the segments 5' to 3' across the origin. On any other landmark, a row past the landmark length rejects its CDS.

## Validation

- A forward-strand CDS of two rows across the origin gives its segments in 5' to 3' order, and its translation reads the codon that spans the origin
- The annotations of `data/` give the same CDSs as before

## Related

- [M-ancestral-node-data-annotation-drops-cds-phase.md](M-ancestral-node-data-annotation-drops-cds-phase.md): another property of CDS segments in the same outputs

## Proposed implementation plan

Step 3 implements decision 9 of the annotation proposal; steps 2 and 4 support it.

1. Fixture: the GFF3 of `NC_003977.2` (hepatitis B virus); oracle: the protein of each CDS equals the GenBank `/translation` of the same record
2. Data: the reader already keeps `##sequence-region` directives (`GffSequenceRegion`, `fn parse_sequence_region()` in `packages/treetime-io/src/gff.rs`). Read `Is_circular=true` from the landmark `region` row as well, so that `fn assemble_feature()` knows the landmark length and circularity of `seqid`
3. Ordering in the annotation reader (`packages/treetime-io/src/gff.rs`, or the normalizer that replaces it), after the coordinate sort: on a circular landmark, when a segment ends at the landmark end and another starts at site 1, rotate the sorted segments so that the segment after the largest gap comes first, then reverse for the minus strand. Split a one-row CDS with `end > landmark length` into two segments the same way. On a landmark without `Is_circular=true`, reject a CDS with a row past the landmark end (a `cds-rejected` note)
4. Tests in `packages/treetime-io/src/__tests__/test_gff.rs`, inline GFF3 literals:
   - Forward-strand CDS of two rows `91..100` and `1..5` on a 100-site circular landmark: expected segments `[91..100, 1..5]` (oracle: GFF3 specification, "Circular genomes")
   - Same CDS on the minus strand: segments `[1..5, 91..100]`
   - One-row CDS `91..105` on a 100-site circular landmark: segments `[91..100, 1..5]`; on a linear landmark: the CDS is rejected
   - Linear landmark with the same rows: coordinate order (no wrap without `Is_circular`)
5. Validate: `just lint-rs`, `just test-rs -E 'package(treetime-io)'`, and `just smoke` on a dataset with an annotation to confirm that the CDSs of `data/` are unchanged
