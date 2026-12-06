# GenBank annotation format not supported

`--annotation` accepts GFF3 only. GenBank flat files (`.gb`, `.gbk`) are not parsed, by decision 13 of [kb/proposals/annotation-interpretation.md](../proposals/annotation-interpretation.md).

## Impact

Most Nextstrain workflows keep their reference as a GenBank file: 109 of the 194 annotation files in 20 Nextstrain pathogen repositories, for example `defaults/reference_seq.gb` of the ncov workflow. Their users must convert the file to GFF3 before they run TreeTime with partitions by CDS or with `--translations`.

augur reads GenBank through Biopython's `SeqIO.read(format="genbank")`. Nextclade accepts GFF3 only.

## Workaround

Use the GFF3 file of the same record, for example the GFF3 download of a RefSeq accession from NCBI, or convert the GenBank file to GFF3 (`bp_genbank2gff3` of BioPerl, or `gt convertseq` and `gt gff3` of GenomeTools).

## Resolution path

The plan and every concern of the parser are in [kb/proposals/genbank-annotation-reader.md](../proposals/genbank-annotation-reader.md): a GenBank front end of the annotation normalizer that builds the same model as the GFF3 reader.

> [!IMPORTANT]
> **Decision required.** Four choices of the GenBank reader need approval before implementation; the proposal gives the options and the evidence in section "Open decisions": several records in one file, GFF3 attributes written as GenBank qualifiers, labels that differ between the GenBank and the GFF3 file of one record, and peptides that lie inside several CDSs (65 of 171 RefSeq peptides).

## Related

- [kb/proposals/annotation-interpretation.md](../proposals/annotation-interpretation.md): the interpretation rules that the GenBank reader shares
- [kb/proposals/codon-aware-ancestral-reconstruction.md](../proposals/codon-aware-ancestral-reconstruction.md): section 6 on the annotation reader
