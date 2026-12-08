# GenBank annotation reader

TreeTime reads annotations in GFF3 only, and rejects a GenBank file with a hint to use the GFF3 file of the same record (decision 13 of [kb/decisions/annotation-interpretation.md](../decisions/annotation-interpretation.md)). This proposal plans a GenBank reader and lists every concern that its parser must handle. Issue: [kb/issues/M-ancestral-genbank-annotation-unsupported.md](../issues/M-ancestral-genbank-annotation-unsupported.md).

## Motivation

- **Nextstrain keeps most references as GenBank**: 109 of the 194 annotation files in 20 Nextstrain pathogen repositories are GenBank files, for example `defaults/reference_seq.gb` of the ncov workflow. augur `translate` reads GenBank or GFF ([translate.py#L353](https://github.com/nextstrain/augur/blob/0d287496eed3816f94d674f5a08201273f479487/augur/translate.py#L353))
- **Conversion is an extra step with its own errors**: a converter must map locations, `/codon_start` and the peptides to GFF3 rows, and the GFF3 written by converters can lack `Parent` links and phases
- **A second representation checks the first**: NCBI publishes each RefSeq record as GenBank and as GFF3, so the two readers can be tested against each other on the same accession

## Design

The GenBank reader is a second front end of the annotation normalizer of [kb/decisions/annotation-interpretation.md](../decisions/annotation-interpretation.md). It builds the same model (CDSs, genes, mature peptides, the source of each value, and the notes), and every decision of that file applies after it without change: CDS rows win (decision 3), genes become CDSs only in records without CDS features (decision 4), a CDS that fails a check is dropped (decision 6), and so on. The parser handles only what is specific to the flat file. The concerns below are that part.

## Concerns of the parser

Corpus counts come from 137 GenBank files: the 28 RefSeq records of the corpus of [kb/decisions/annotation-interpretation.md](../decisions/annotation-interpretation.md#evidence), and the 109 GenBank files of the Nextstrain pathogen repositories.

### File and record

- **Format detection**: by content, not by file extension: a GenBank file starts with `LOCUS`. The GFF3 reader uses the same test for its error until this reader lands
- **Several records in one file**: a segmented genome can come as one file with one record per segment. None of the 137 files has more than one record. Open decision 1
- **`LOCUS` line**: the sequence length replaces `##sequence-region` in the check against the alignment length, and the topology `circular` replaces `Is_circular=true` (decision 9 of the annotation proposal). 2 of the 137 files are circular
- **`ORIGIN` sequence**: the reader does not need it to read features. A record with `CONTIG` instead of a sequence is accepted on the same terms. The sequence makes optional checks possible: a start codon where the first phase was assumed, a stop codon at the end of a complete CDS, and the `/translation` of each CDS
- **Compressed files**: as for every input, a path that ends in `.gz`, `.bz2`, `.xz` or `.zst` reads a compressed file

### Locations

The feature table location grammar ([INSDC Feature Table Definition](https://www.insdc.org/submitting-standards/feature-table/), section 3.4) differs from GFF3 rows:

- **Grammar**: `a..b`, a single base `a`, `complement(...)`, `join(...)`, `order(...)`, the partial marks `<a` and `>b`, a site between two bases `a^b`, and remote references `ACC.1:a..b` into another record. In the corpus, 57 CDSs use `join`, 410 use `complement`, and 2 CDSs use `<` and `>` (`<1..>450`, the N450 window of the measles references). No CDS uses `order`, `^` or a remote reference
- **Unsupported forms**: a CDS with `order`, `^` or a remote reference is rejected with a note (decision 6), because none of them gives an ordered set of codons in this record
- **Segment order**: the parts of `join` are written 5' to 3', and `complement(join(a, b))` reverses the whole join. The reader keeps this order and never sorts by coordinate, unlike GFF3 rows, whose order the reader must derive
- **Overlapping and skipped bases**: ribosomal slippage repeats a base (`join(266..13468,13468..21555)`, SARS-CoV-2 ORF1ab), and RNA editing repeats a base (Nipah virus V, `join(2406..3624,3624..3775)`) or skips one (Nipah virus W, `join(2406..3623,3625..3757)`). The reader reads the parts as written
- **Origin crossing**: on a circular record, a join such as `join(2309..3182,1..1625)` crosses the origin. On a linear record, the same location is rejected (decision 9)
- **Partial ends**: `<` on the 5' end and `>` on the 3' end map to the partial marks of the model, which decide the first-phase rule and the length check (decisions 6 and 7)

### Qualifiers

- **Syntax**: a value in double quotes can span several lines; `""` inside a value is one quote (section 3.3.3.1 of the feature table definition); continuation lines join with a space, except in `/translation`, which joins without a space. Some values have no quotes (`/codon_start=1`), and some qualifiers have no value (`/pseudo`, `/ribosomal_slippage`)
- **`/codon_start`**: the first-segment phase is `codon_start - 1`. In the corpus, 1094 CDSs have `/codon_start=1`, 237 have none, and no CDS has 2 or 3. The feature table makes `/codon_start` optional and defines no default. An absent value reads as phase 0 with a `phase-assumed-0` note, as a first phase `.` does in GFF3. A CDS with `<` at its 5' end and no `/codon_start` is rejected (decision 7)
- **`/transl_table`**: kept for the translations. No CDS in the corpus has one (the standard code)
- **Exceptions**: `/exception`, `/transl_except`, `/ribosomal_slippage` and `/artificial_location` are kept as exceptions of the CDS (decision 1). In the corpus, 19 CDSs have `/exception`, 7 `/ribosomal_slippage`, and 1 `/transl_except`
- **`/pseudo` and `/pseudogene`**: a CDS or a gene with one of these codes no functional protein: such a CDS is rejected with a note, and such a gene never becomes a CDS (decision 4)
- **`/translation`**: not used to read the features; it is the oracle of the tests below, and an optional check when the record has a sequence
- **GFF3 attributes as qualifiers**: 37 CDSs of Nextstrain GenBank files carry `/Name`, `/ID`, `/Parent`, `/gbkey` and `/Dbxref`, written by a conversion tool. Open decision 2

### Feature model

- **Feature types**: `CDS`, `gene` and `mat_peptide`. Other features (`5'UTR`, `3'UTR`, `misc_feature`, `stem_loop`, `source`) are ignored
- **Gene link**: GenBank has no `Parent`. A CDS links to the gene with the same `/locus_tag` when exactly one gene has it, else to the gene with the same `/gene` when exactly one gene has it. In the corpus, 968 of the 1331 CDSs have `/locus_tag` and 1246 have `/gene`. As in decision 2, the link serves the display, the outputs and the hints only
- **Labels**: the name rule of decision 2 reads qualifiers in place of attributes, but GenBank and the GFF3 of NCBI give one record different labels. The NCBI GFF3 writes `Name=YP_009724389.1` (the protein accession) on the CDS, so its label is the accession. GenBank has no `/Name`, so the first qualifier of the list is `/gene=ORF1ab`, and pp1a and pp1ab of SARS-CoV-2 both have it. Open decision 3
- **Peptides**: a `mat_peptide` has no parent link, so it attaches by containment (decision 11). In the RefSeq corpus, 65 of 171 peptides have several candidate CDSs, because NCBI writes the shared peptides once for each polyprotein: nsp1 to nsp10 of SARS-CoV-2 appear under pp1ab and again under pp1a. Containment alone rejects both copies. In NCBI flat files, the peptides of a CDS follow that CDS: in `NC_045512.2`, the pp1ab CDS comes first, then its peptides. The `/gene` qualifier of a peptide (137 of 193 peptides) names the gene, which pp1a and pp1ab share. Open decision 4
- **Records without CDS features**: a record with `gene` features only follows decision 4 of the annotation proposal

## Open decisions

1. **Several records in one file**
   - (a) one record per file, as one sequence per GFF3 file; a file with several records is an error
     - (+) **Same contract as GFF3**
     - (-) **Segmented references must be split into files**
   - (b) select the record by the alignment name or by an accession setting
     - (+) **One file for a segmented genome**
     - (-) **A new setting**, and a matching rule between record and alignment
2. **GFF3 attributes in GenBank files**
   - (a) ignore them; links come from `/locus_tag` and `/gene`
     - (+) **One rule** for every GenBank file
     - (-) **Discards a `/Parent` link** that the writer gave
   - (b) honor `/Parent` and `/ID` when present
     - (+) **Keeps the links** of these files
     - (-) **Two link mechanisms** in one format
3. **Labels**
   - (a) read the name rule over the qualifiers as written, with `/protein_id` for a repeated name
     - (+) **Labels from the file's own names** (`ORF1ab`, `S`)
     - (-) **The GFF3 and the GenBank file of one record give different labels**
   - (b) map the qualifiers to the attributes that NCBI writes in GFF3 (`/protein_id` to `Name`), so both formats give the same labels
     - (+) **One label per CDS across formats**
     - (-) **RefSeq labels are accessions** in both formats
4. **Peptides with several candidates**
   - (a) reject them (decision 11 as it stands)
     - (+) **No inference beyond containment**
     - (-) **Loses nsp1 to nsp10** of a SARS-CoV-2 GenBank reference
   - (b) attach a peptide to the nearest candidate CDS before it in file order
     - (+) **Reads NCBI files fully**
     - (-) **File order is a convention** of NCBI, not a rule of the format
   - (c) attach one copy of identical peptides to each candidate, in file order
     - (+) **Matches how NCBI writes shared peptides**
     - (-) **Depends on file order too**

## Tests

- **Equivalence**: for each of the 28 RefSeq records, the GenBank reader and the GFF3 reader give the same model: segments, strands, phases, gene links and peptides, and the same labels if open decision 3 chooses (b)
- **Oracle**: the protein of each CDS equals its `/translation`
- **Unit cases**: every location form above, a multi-line quoted qualifier with `""`, a CDS with `<` and no `/codon_start`, a circular join and the same join on a linear record, `/pseudo`

## Parser

A maintained Rust crate is preferred to a hand-written parser, because the location grammar and the qualifier syntax have many edge cases. `gb-io` (version 0.9.0, [repository](https://github.com/dlesl/gb-io)) describes itself as a library for parsing, writing and manipulating GenBank files. It needs a check of the concerns above and a supply-chain review before adoption.
