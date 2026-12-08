# Interpretation of genome annotations

TreeTime reads a GFF3 annotation to find the coding sites of an alignment. Three features use the result:

- the partition rules that select sites by CDS, peptide and codon position ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#partition-rules))
- the translations of `ancestral --translations`
- the CDS annotations of the augur node data and the Auspice outputs

This file records how the reader interprets an annotation: which rows define a CDS, which missing values the reader deduces, which values it refuses to deduce, and how it reports each case.

**Type**: Scientific and large design choice for v1: the reader decides the coding sites, codon positions and proteins of every annotated run.

**Status**: Approved on 2026-12-09.

**Implementation**: `fn annotation_parse()` ([packages/treetime-io/src/annotation/read.rs#L22](../../packages/treetime-io/src/annotation/read.rs#L22)) builds `struct Annotation` ([packages/treetime-io/src/annotation/model.rs#L6](../../packages/treetime-io/src/annotation/model.rs#L6)); `fn coding_view()` ([packages/treetime/src/partition/coding.rs#L11](../../packages/treetime/src/partition/coding.rs#L11)) checks it against the alignment and gives each site its owner and codon position.

## Motivation

Real annotations are often incomplete, or written for another tool. A reader that accepts only complete GFF3 rejects each of these files:

- **Gene rows only**: many Nextstrain annotations have `gene` rows and no `CDS` rows, because the default GFF reader of augur reads only `gene`, `source` and `region` rows ([sequences.py#L330-L360](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/io/sequences.py#L330-L360)). 28 of the 105 distinct annotations of the Nextclade datasets have this form
- **One defective CDS**: the RefSeq record of Nipah virus (`NC_002728.1`) has a W protein CDS of 1351 nucleotides, which is not divisible by 3: its codons give the NCBI protein, and one more base follows the stop codon
- **Strand `.`**: the two RSV annotations of the Nextclade datasets write strand `.` on every CDS row
- **Phase `.`**: the mumps annotation of the Nextclade datasets writes `.` on every CDS row, although the lengths of the segments determine the phases
- **Mature peptides**: RefSeq polyproteins describe their cleavage products as `mature_protein_region_of_CDS` rows

To read such files, the reader must deduce values. A wrong deduction gives wrong coding sites, codon positions and proteins, and no error shows it. Nextclade shows the risk. It treats a gene without CDS as a CDS ([gene.rs#L99](https://github.com/nextstrain/nextclade/blob/9a403ad59a9086fda914f3a949d03c652c00b17a/packages/nextclade/src/gene/gene.rs#L99)), and it reads CDS rows on their own only when the file has no gene rows at all ([gene_map.rs#L270-L282](https://github.com/nextstrain/nextclade/blob/9a403ad59a9086fda914f3a949d03c652c00b17a/packages/nextclade/src/gene/gene_map.rs#L270-L282)). Two open issues show the effects:

- **Dropped CDS** ([nextstrain/nextclade#1576](https://github.com/nextstrain/nextclade/issues/1576)): in an H5N1 M segment annotation, M2 has a gene row and CDS rows, and M1 has a CDS row only. Nextclade drops M1 without a message. A maintainer wrote that for "the half-genes-half-CDS thing" of this file, "I don't know what to do"
- **Phantom CDS** ([nextstrain/nextclade_data#221](https://github.com/nextstrain/nextclade_data/issues/221)): the hepatitis A virus gene `HAVgs1` spans the genome and has no CDS. Nextclade reads it as a CDS, which fails as "not divisible by 3". A maintainer wrote that Nextclade "treats genes without CDS as CDS" for backward compatibility, and that the team "ended up giving up" on GFF files pulled from GenBank

The goal: read an incomplete annotation where the file determines the missing value, refuse a value that the file leaves open, and show every deduction.

## Strategy

- **One normalizer**: one reader turns a GFF3 file into one model of CDSs, genes and mature peptides. Partitions, translations and outputs read only this model, so they always agree about a CDS
- **The CDS is the coding unit**: coding sites come from `CDS` rows. A `gene` row describes a coding unit only in a sequence that has no `CDS` rows
- **Deduce only what the file determines**: the reader deduces a value when the rest of the file fixes it, such as the phase of a later segment from the lengths of the segments before it. It never guesses a value that the file leaves open, such as the strand of a CDS without a parent
- **Fail per CDS**: a CDS that fails a check is left out with a warning, and the reader reads the rest of the file. A setting that names a left-out CDS is an error
- **Show every deduction**: each deduction and each rejection gives a note with the line, the kind, the CDS or gene, and the value or the reason

## Terms

- **CDS**: a coding sequence: the `CDS` rows that share one `ID`, or one `CDS` row without `ID`. Each row is a segment
- **Gene**: a `gene` row. It links its CDSs through their `Parent` attribute, and gives a name for display
- **Mature peptide**: a `mature_protein_region_of_CDS` row: one part of the protein of a CDS after cleavage, such as nsp12 of the SARS-CoV-2 ORF1ab polyprotein
- **Sequence**: the landmark in column 1 (`seqid`)
- **Phase**: column 8, the number of bases to remove from the 5' end of a segment to reach the first base of a codon ([GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/fe73505276dd324bf6a55773f3413fe2bed47af4/gff3.md?plain=1))
- **Partial end**: a CDS is partial at its 5' end when a row has `partial=true` and the range attribute of that end: `start_range` on the plus strand, `end_range` on the minus strand (NCBI convention); the 3' end takes the other attribute
- **Owner**: the CDS that owns a coding site: the longest CDS that covers it, ties to the lower start, then the label ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#partition-rules))
- **Note**: the record of one deduction or one rejection

## Decisions

Each decision gives the rule, the reason, the options that were weighed, and the evidence. Counts come from the corpus in section "Evidence". Marks: (+) advantage, (=) neutral, (-) disadvantage.

### 1. One normalizer feeds partitions, translations and outputs

**Rule**: one reader builds the annotation model. For each CDS it keeps the label, the sequence, the segments in 5' to 3' order, the strand, the phase of each segment, the partial ends, the exceptions (`exception`, `transl_except`), the gene link, the mature peptides, and the source of each value (the file, or a deduction). It also keeps each left-out CDS with its reason and fix, the genes, the sequences and the notes.

**Why**: two readers of one annotation give two answers to the question "which CDSs exist, and where are their codons". One model gives one answer.

### 2. The CDS is the unit; labels and gene links

**Rule**:

- The label of a CDS is its first name attribute in the order of `NAME_ATTRS` ([packages/treetime-io/src/annotation/rows.rs#L13](../../packages/treetime-io/src/annotation/rows.rs#L13), the list of Nextclade), or its `ID` when the name repeats in the file. Partition rules, `--cds-selection`, translation file names and outputs use this one label
- A CDS whose label the file does not fix is left out on its own (decision 6), and the other CDSs read: a CDS without a name attribute and without `ID`, a CDS whose name repeats and that has no `ID`, and the CDSs whose labels are still equal after the `ID` replaced a repeated name
- A CDS links to its gene through `Parent`, also through an `mRNA` or `transcript` row. The `gene` or `gene_name` attribute of a CDS links it to the gene of that name only when exactly one gene of the CDS's sequence has that name. Nextstrain and Nextclade annotations write `gene_name` on gene and CDS rows and no `Parent`, so without this link their CDSs have no gene
- The gene link fills the `gene` field of the augur node data and the Auspice output, and gives a hint when a setting names a gene instead of a CDS. Settings accept CDS labels only

**Why**: one gene can have several CDSs, and each CDS has its own codons. In RefSeq SARS-CoV-2 (`NC_045512.2`), the gene `GU280_gp01` (ORF1ab) is the parent of two CDSs: pp1ab (`YP_009724389.1`) and pp1a (`YP_009725295.1`). A unit per gene would merge them. A link by the `gene` attribute alone can join a CDS to the wrong gene when two genes share a name. A CDS without a label that tells it apart cannot be named by a setting, and its failure must not block the CDSs that have labels.

**Options**:

- **CDS as the unit** (chosen)
  - (+) **One label per coding unit** in every setting and output
  - (=) **A CDS and a gene with the same name do not conflict**: the gene is only a link
- **Gene as the unit**
  - (-) **Merges CDSs** of one gene, such as pp1a and pp1ab

### 3. CDS rows always win

**Rule**: in a sequence that has at least one `CDS` row, a `gene` row never becomes a CDS. A gene without a CDS gets a `gene-without-cds` note.

**Why**: in such files, a gene without a CDS is not a coding unit of its own. Making it a CDS invents a coding region, and a switch per file drops real CDSs.

**Evidence**:

- In the 28 RefSeq records, 5 genes have no CDS, and all 5 have a non-coding biotype: `HTLV1gp1`, `HTLV1gp2`, `pro` and `pol` of HTLV-1 (`NC_001436.1`, biotype `other`), and `HAVgs1` of hepatitis A virus (`NC_001489.1`, biotype `misc_RNA`)
- The influenza A PB1 segment (`NC_026435.1`) has the gene PB1-F2 with `gene_biotype=other`, the note "nonfunctional PB1-F2 protein due to mutation", and no CDS
- The 13 annotations of the Nextclade datasets that have gene and CDS rows have no gene without a CDS

**Options**:

- **CDS rows win in their sequence** (chosen)
  - (+) **Never invents a CDS** next to real CDS rows, and never drops a CDS row
- **A gene without CDS becomes a CDS** (Nextclade)
  - (-) **Phantom CDSs**: `HAVgs1` (nextclade_data#221), PB1-F2
- **CDS rows count only when the file has no genes** (Nextclade)
  - (-) **Drops CDSs without a gene parent** (nextclade#1576)

### 4. Genes become CDSs only in sequences without CDS rows, after checks

**Rule**: in a sequence that has no `CDS` rows, each gene that passes every check below becomes one CDS with phase 0 and a `cds-from-gene` note. A gene that fails a check gets a `gene-not-converted` warning that names the check (`fn gene_check()`, [packages/treetime-io/src/annotation/genes.rs#L180](../../packages/treetime-io/src/annotation/genes.rs#L180)).

- no `pseudo=true`, and no biotype other than `protein_coding` (`gene_biotype`, `biotype`)
- exactly one row
- strand `+` or `-`
- no `exception` attribute
- length divisible by 3

**Why**: in augur's convention a gene row is the coding unit, and many Nextstrain annotations follow it. The checks exclude the cases that a gene row cannot express: a spliced gene (one row), an unknown strand, and a gene that codes no protein.

**Evidence**: the 28 distinct gene-only annotations of the Nextclade datasets have 129 genes, and all 129 pass the checks. Each of these files declares the length of its sequence.

**Options**:

- **Automatic, in gene-only sequences only** (chosen)
  - (+) **Reads every gene-only annotation** of the Nextclade datasets
  - (+) **Never applies next to CDS rows**, where the genes without CDS are non-coding (decision 3)
  - (+) **Matches the augur convention**, in which a gene row is the coding unit
  - (-) **Cannot detect a spliced gene written as one row** whose length is divisible by 3. No such file was found
- **Only when the user declares it**: a setting per file or per gene marks gene rows as coding
  - (+) **Nothing is inferred** about coding without the user's word
  - (-) **Every gene-only file needs an extra setting**, also the SARS-CoV-2 and influenza annotations of Nextstrain
- **Never**: an error for files without CDS rows
  - (-) **Rejects files that augur reads**

### 5. No CDS from mRNA or exon rows

**Rule**: `mRNA`, `transcript` and `exon` rows never define coding sites. They only link a CDS to its gene.

**Why**: exons include the untranslated regions, so their rows do not give the start and the end of the coding region.

### 6. A CDS that fails a check is left out

**Rule**: a CDS that fails one of the checks below gets a `cds-rejected` warning that names the reason and the fix. The partitions, the translations and the outputs leave it out, and its sites count as non-coding unless another CDS owns them. A partition rule or `--cds-selection` that names a left-out CDS is an error that repeats the reason. A run that needs CDSs and has none left is an error.

| Check                                                                                                           | Example of a failure                                                            |
| --------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------- |
| A label that tells the CDS apart (decision 2)                                                                   | two CDS rows `Name=B` without `ID`                                              |
| All segments on one sequence and one strand                                                                     | a CDS whose rows mix `+` and `-`                                                |
| Strand `+` or `-`, or `.` with one parent strand (decision 8)                                                   | strand `.` and no parent gene                                                   |
| First-segment phase known (decision 7)                                                                          | phase `.` on a CDS that is partial at its 5' end                                |
| Every later phase equals the phase from the cumulative length (decision 7)                                      | phase 1 where the segments before give 2                                        |
| Coding length after the first phase divisible by 3, unless the CDS is partial at its 3' end                     | Nipah virus W, 1351 nucleotides                                                 |
| Every segment inside the sequence, or across its origin on a circular sequence with a known length (decision 9) | a segment that ends past the sequence length on a sequence that is not circular |

The reader still stops the whole file on errors that concern the file, not one CDS: a line that does not parse, coordinates that are not numbers or that start after their end, and a GenBank or GTF file (decision 13). The checks of the annotation against its alignment also stop the run (`fn check_annotation()`, [packages/treetime/src/partition/coding.rs#L251](../../packages/treetime/src/partition/coding.rs#L251)): all CDSs on one sequence, a `##sequence-region` line for that sequence from 1 to the alignment length, and every segment inside the columns of the alignment.

Strand and phase failures use this same rule, so one mechanism handles every failure of one CDS. With this rule, the two RSV annotations of the Nextclade datasets, which write strand `.` and have no gene rows, give no CDS, and a run that needs their CDSs stops with the fix "write `+` or `-` in column 7".

**Why**: one defective CDS must not block a usable file. Leaving it out is safe, because the run does not use the CDS at all. The risk is a warning that the user does not see, so the dry run, the web preview and the run record list every left-out CDS.

**Options**:

- **Leave that CDS out with a warning** (chosen)
  - (+) **Real RefSeq files become readable**, such as Nipah virus
  - (=) **The sites of the left-out CDS count as non-coding** unless another CDS owns them. Nipah W lies inside P, so P owns its sites
  - (-) **A warning can be missed**; the dry run and the preview list it
- **Stop the whole file**
  - (+) **Nothing is lost silently**
  - (-) **One bad CDS blocks the file**

### 7. Phase

**Rule**:

- **Later segments**: the phase of segment i is (3 - (L mod 3)) mod 3, where L is the coding length of the segments before it, minus the phase of the first segment. A phase `.` takes this value, with a `phase-derived` note. A given phase that differs from it rejects the CDS (decision 6), because the file contradicts itself and either value could be wrong
- **First segment**: a given phase 0, 1 or 2 is used as given. A phase `.` reads as 0, with a `phase-assumed-0` note, because a complete CDS starts with its start codon. A CDS that is partial at its 5' end with phase `.` is rejected, because the file does not fix its frame. The GFF3 specification requires a phase on every CDS row for this reason
- **3' end**: a CDS that is partial at its 3' end is exempt from the check that its coding length is divisible by 3 (`fn check_coding_length()`, [packages/treetime-io/src/annotation/cds.rs#L358](../../packages/treetime-io/src/annotation/cds.rs#L358)). The partial ends follow the strand (`fn partial_ends()`, [cds.rs#L260](../../packages/treetime-io/src/annotation/cds.rs#L260)), because `start_range` and `end_range` give the lower and the upper coordinate, and the 5' end of a minus-strand CDS is its upper coordinate

**Evidence**:

- In the 28 RefSeq records, all 517 CDSs have phase 0 on their first segment, and every given phase of a later segment equals the derived phase
- Built with these rules, 516 of the 517 RefSeq CDSs translate to exactly the protein of the GenBank `/translation`, including ribosomal frameshifts, RNA editing, minus-strand CDSs, and hepatitis B virus CDSs across the origin. The exception is HIV-1 `nef` (`NC_001802.1`), whose record has a `transl_except`
- In the Nextclade datasets, every given phase of a later segment equals the derived phase. The mumps annotation writes `.` on all 11 CDS rows. Its CDSs P and I have two rows each, which overlap to model RNA editing, and the derived phase gives the frame of the second row

**Options**:

- **Derive later phases, read a first `.` as 0** (chosen)
  - (+) **Reads the mumps annotation** and keeps every frame that the file determines
- **Require an explicit phase on the first segment**
  - (+) **No assumption** about the start codon
  - (-) **Rejects files that write `.` everywhere**, such as the mumps annotation

### 8. Strand `.` and `?`

**Rule**: strand `?` (relevant but unknown) reads as `.`. A CDS with strand `.` takes the strand of its parent when it has exactly one parent (through `Parent`, also through an `mRNA` row) with strand `+` or `-`, with a `strand-from-parent` note. Otherwise the CDS is rejected (decision 6) with the fix "write `+` or `-` in column 7".

**Why**: the strand decides the reading direction, the codon positions and the protein. A default strand gives a wrong protein on every CDS of the other strand, and no error shows it. Nextclade reads `.` as forward without a message ([gene.rs#L45-L46](https://github.com/nextstrain/nextclade/blob/9a403ad59a9086fda914f3a949d03c652c00b17a/packages/nextclade/src/gene/gene.rs#L45-L46)). Both `.` and `?` leave the reading direction open, so one rule covers both.

**Evidence**: the two RSV annotations of the Nextclade datasets (`nextstrain/rsv/a/EPI_ISL_412866`, `nextstrain/rsv/b/EPI_ISL_1653999`) are the only annotations with strand `.` in the corpus. They have no gene rows.

**Options**:

- **The parent's strand, else a rejection** (chosen)
  - (+) **Never wrong**: the strand comes from the file
  - (-) **Files with neither a strand nor a parent** need an edit
- **Always a rejection**
  - (+) **Simplest, and never wrong**
  - (-) **Rejects files whose parent gene carries the strand**
- **Read as `+` with a warning**
  - (+) **Reads the RSV files**
  - (-) **Silently wrong** on a genome with genes on both strands that is written all `.`

### 9. Sequence length and circular genomes

**Rule**:

- **Length**: the length of a sequence comes only from its `##sequence-region` line. A `region` row with `Is_circular=true` marks the sequence of a `##sequence-region` line as circular, and gives no length
- **Origin**: a CDS that crosses the origin needs a circular sequence. The reader reads both forms of the GFF3 specification: one row whose end exceeds the sequence length, and rows that end at the last site and start at site 1. It orders the segments 5' to 3' across the origin (`fn order_pieces()`, [packages/treetime-io/src/annotation/segments.rs#L4](../../packages/treetime-io/src/annotation/segments.rs#L4)). On a sequence that is not circular, a row past the sequence end rejects its CDS (decision 6), and rows at both ends read in coordinate order, as on any linear sequence
- **Circular without length**: on a sequence marked circular that has no `##sequence-region` line, every CDS is rejected, with the fix "add the line `##sequence-region <id> 1 <length>`", because no length places the origin that the CDS may cross

**Why**: only the flag tells a CDS across the origin from a defective row, and only the declared length tells where the origin is. A partition run needs the `##sequence-region` line anyway to check the annotation against the alignment (decision 6), so one source of the length serves both checks.

**Evidence**: the hepatitis B virus record `NC_003977.2` (3182 nucleotides, `Is_circular=true`) writes three CDSs as one row past the sequence end (2309..4807, 2850..4019, 3174..4019). Their translations match the GenBank `/translation` (decision 7).

### 10. Mature peptides

**Rule**:

- **Peptides written as `CDS` rows stay CDSs**. The bundled dengue annotation writes `pr` as a CDS inside the CDS `M`; `M` owns its sites by the longest-CDS rule
- **A `mature_protein_region_of_CDS` row is a peptide of its parent CDS**. It reads the codons of its parent: the codon position of a site comes from the parent's segment. It does not compete in the longest-CDS rule, and it owns a site only where its parent owns it
- **Nested peptides**: among the peptides of one CDS, the shortest peptide that covers a site owns it; ties go to the lower start, then to the label. Sites of the CDS outside every peptide stay with the CDS
- **Labels**: the same name rule as for CDSs (decision 2), unique within the parent CDS. The `ID` replaces a label that repeats within one parent
- **Checks**: a peptide with rows outside the coding sites of its parent, or with a first base that is not the first base of a codon of its parent, gets a `peptide-rejected` warning and is left out

**Why**:

- **Frame of the parent**: a peptide is a part of the parent's protein, so its codons are the parent's codons
- **Shortest wins**: a longer peptide that contains others is a precursor. Longest-wins would give the precursor every site and hide its products
- **Labels within the parent**: a rule reaches a peptide through its CDS (decision 12), so the label needs no uniqueness across CDSs. File-wide uniqueness would replace repeated labels with IDs such as `id-YP_009724389.1:1..180`

**Evidence**:

- 14 of the 28 RefSeq records have peptides: 171 peptides in 178 rows, all with a `Parent` that names their CDS. All 171 take their label from `product`, and 130 of these labels contain spaces, such as "RNA-dependent RNA polymerase". No label repeats within its parent, and 20 labels repeat across the pp1a and pp1ab CDSs of SARS-CoV-2
- 13 peptides contain another peptide of the same CDS. In dengue virus 1 (`NC_001477.1`) and 2 (`NC_001474.2`), `anchored capsid protein ancC` contains `capsid protein C`, and in dengue virus 2, `membrane glycoprotein precursor prM` contains `protein pr` and `membrane glycoprotein M`. With shortest-wins, C owns 97..396 of `NC_001474.2` and ancC owns 397..438

### 11. Peptides without a parent attach by containment

**Rule**: a peptide without a `Parent` attaches to the one CDS that contains all its rows, on the same strand, with the first base of the peptide at the first base of a codon of that CDS (`fn attach_peptides()`, [packages/treetime-io/src/annotation/peptides.rs#L8](../../packages/treetime-io/src/annotation/peptides.rs#L8)). It gets a `peptide-attached` note. With no candidate or with several candidates, the peptide gets a `peptide-rejected` warning; a partition rule that names it is an error.

**Why**: converters and GenBank `mat_peptide` features give no parent link. A peptide that lies inside exactly one CDS, in its frame, belongs to that CDS.

**Evidence**: with their `Parent` removed, 106 of the 171 RefSeq peptides have exactly one candidate, which is their declared parent in every case. The other 65 have several candidates, which always include the declared parent: the pp1a and pp1ab polyproteins of SARS-CoV-2 share nsp1 to nsp10, and the gag, gag-pro and gag-pro-pol polyproteins of HTLV-1 share their gag peptides. No peptide gets a wrong parent. The Nextclade datasets have no peptide row without `Parent`.

**Options**:

- **Attach by containment** (chosen)
  - (+) **Peptides without a link work** without extra settings
  - (-) **An inference**, limited to the case with one candidate and shown in the notes
- **Require an explicit link**: `Parent`, or a link that the user gives
  - (+) **No inference**
  - (-) **Peptides without a link are unusable** without manual work

### 12. Partition rules select peptides through their CDS

**Rule**: a partition rule selects sites by CDS (`cds`) and by codon position (`codon_positions`). A `peptides` key inside a coding rule splits the selected CDSs into their peptides.

```yaml
partitions:
  - { cds: [ORF1ab], peptides: each } # ORF1ab.nsp1, ..., ORF1ab.nsp16, ORF1ab.rest
  - { cds: each-rest } # every other CDS
```

- `peptides` takes the value forms of the other keys: `all` (one block, the default: no split), `each` (one partition per peptide), `rest` (the peptides that no other rule selects), `each-rest`, a list (one block), and a list of lists (one block per inner list). Values are peptide labels
- A label names the peptide of that label in every CDS of the rule's CDS block
- The sites of a selected CDS outside every peptide form one more block, named `rest`, with the values `each`, `each-rest` and `rest`. In RefSeq SARS-CoV-2, the stop codon of ORF1ab (21553..21555) lies after nsp16 and goes to `ORF1ab.rest`. With a list, these sites stay unselected, and the coverage check of the partition rules reports them
- Partition names join the parts with `.`: the CDS block, the peptide block, the codon block (`ORF1ab.nsp12.cp3`)
- `cds: each` stays one partition per CDS

**Why**: the CDS stays the unit, and peptides refine it with the same grammar as the other keys.

**Options**:

- **A peptides key inside a CDS selection** (chosen)
  - (+) **The CDS stays the unit**; peptides refine it
  - (+) **Same grammar** as `cds` and `codon_positions`
  - (-) **One more key**
- **Peptide labels on the `cds` key**: `cds: [nsp12, nsp13]`
  - (+) **No new key**
  - (-) **Mixes two levels in one list**: a peptide and its parent in one rule select the same sites
  - (-) **Labels must be unique in the file**, so the repeated RefSeq peptide labels fall back to IDs

### 13. GFF3 is the only input format

**Rule**: `annotation` reads GFF3. A GenBank file (first line `LOCUS`) or a GTF file (attributes in the form `gene_id "..."; transcript_id "...";`) is an error that names the format and the fix: use the GFF3 file of the same record. GenBank input is planned in [kb/proposals/genbank-annotation-reader.md](../proposals/genbank-annotation-reader.md).

**Options**:

- **GFF3 only** (chosen)
  - (+) **One parser** and one feature model
  - (-) **An extra step** for the many Nextstrain workflows that keep their reference as GenBank: 109 of the 194 annotation files in 20 Nextstrain pathogen repositories
- **GFF3 and GenBank through one normalizer**
  - (+) **Reads Nextstrain GenBank references directly**
  - (-) **A second parser** with its own feature model

No pathogen reference in the corpus uses GTF.

### 14. Attribute text

**Rule**: the reader trims spaces around attribute keys and values, and removes one pair of double quotes around a value.

**Why**: 12 annotation files of the Nextclade datasets write quoted values such as `gene_name="HA"`, and the annotation of the Nextstrain ncov workflow writes ` gene_name=E` with a leading space. Without this rule, the quotes and the space become part of the label, and a rule that names `HA` does not find the CDS.

## Notes

The reader writes one note per deduction or rejection, with the line, the kind, the CDS or gene, and the value or the reason (`struct Note`, `enum NoteKind`, [packages/treetime-io/src/annotation/model.rs#L222-L244](../../packages/treetime-io/src/annotation/model.rs#L222-L244)).

| Kind                 | Trigger                                                                              | Result                         | Level   |
| -------------------- | ------------------------------------------------------------------------------------ | ------------------------------ | ------- |
| `cds-from-gene`      | a gene in a sequence without CDS rows passes the gene checks (decision 4)            | one CDS from the gene row      | info    |
| `gene-not-converted` | a gene in a sequence without CDS rows fails a gene check (decision 4)                | no CDS; the failed check named | warning |
| `gene-without-cds`   | a gene in a sequence with CDS rows has no CDS (decision 3)                           | no CDS                         | info    |
| `phase-derived`      | a later segment has phase `.` (decision 7)                                           | the phase from the lengths     | info    |
| `phase-assumed-0`    | the first segment of a CDS that is complete at its 5' end has phase `.` (decision 7) | phase 0                        | info    |
| `strand-from-parent` | a CDS with strand `.` has one parent with a strand (decision 8)                      | the parent's strand            | info    |
| `cds-rejected`       | a CDS fails a check (decision 6)                                                     | CDS left out; reason and fix   | warning |
| `peptide-attached`   | a peptide without `Parent` has one candidate CDS (decision 11)                       | linked to that CDS             | info    |
| `peptide-rejected`   | a peptide has no or several candidates, or does not fit its parent (10, 11)          | peptide left out; reason       | warning |

- **Console**: one line per kind with the count and the first example (`fn note_lines()`, [packages/treetime-io/src/annotation/notes.rs#L4](../../packages/treetime-io/src/annotation/notes.rs#L4)), such as `annotation.gff3: 12 CDSs made from gene rows (the sequence has no CDS rows), first 'ORF1a' (line 6): ...`. The warning kinds go to the run warnings
- **Dry run and web preview**: every CDS with its gene, segments, strand, phase, the source of each value (file or deduction) and its peptides, followed by every note
- **Run record**: stores every note

## Evidence

| Corpus                           | Source                                                                                                                                                    | Files                          |
| -------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------ |
| RefSeq virus records             | NCBI RefSeq, each record as GFF3 and as GenBank                                                                                                           | 28 records                     |
| Nextclade datasets               | `genome_annotation.gff3` files of [nextstrain/nextclade_data](https://github.com/nextstrain/nextclade_data) at `8b30206758f970022f06933df8c5064a0b6b5348` | 117 files, 105 distinct        |
| Nextstrain pathogen repositories | annotation files of 20 repositories (ncov, mpox, seasonal-flu, avian-flu, dengue, measles, rsv, and others), default branch on 2026-12-04                 | 194 files: 109 GenBank, 85 GFF |

RefSeq accessions: `NC_001436.1`, `NC_001474.2`, `NC_001477.1`, `NC_001489.1`, `NC_001498.1`, `NC_001526.4`, `NC_001612.1`, `NC_001781.1`, `NC_001802.1`, `NC_001959.2`, `NC_002016.1`, `NC_002017.1`, `NC_002020.1`, `NC_002022.1`, `NC_002031.1`, `NC_002058.3`, `NC_002549.1`, `NC_002645.1`, `NC_002728.1`, `NC_003977.2`, `NC_004102.1`, `NC_004162.2`, `NC_005301.3`, `NC_006998.1`, `NC_009942.1`, `NC_012532.1`, `NC_045512.2`, `NC_063383.1`. The PB1-F2 record `NC_026435.1` was read on its own.

Method: a reading script grouped the `CDS` rows by `ID`, ordered the segments 5' to 3', derived the phases, extracted each CDS from the sequence of the GenBank record, translated it with the standard genetic code, and compared the protein with the `/translation` qualifier of the CDS with the same `protein_id`. The GenBank `/translation` is NCBI's protein, so it is an oracle independent of the GFF3 rows.

## Verification

- **Unit cases** with inline GFF3 (`packages/treetime-io/src/__tests__/test_annotation_read.rs`): the layout of nextclade#1576 (a CDS with a gene parent and a bare CDS, both read); genes made into CDSs in a gene-only sequence, and the gene checks; a gene without CDS next to CDS rows; phase `.` on the first and on a later segment, and a later phase that contradicts the lengths; partial ends by strand; strand `.` with one parent and without a parent; a CDS across the origin in both forms, with and without `Is_circular=true`; the gene link by a unique gene name; quoted and space-padded attributes; nested peptides and the peptide checks; a peptide without `Parent` with one and with two candidates; a CDS of 1351 nucleotides next to valid CDSs; CDS rows without `ID`; the label rules; GenBank and GTF input
- **Real files** (`packages/treetime-io/src/__tests__/test_annotation_ncbi.rs`): `NC_045512.2` (frameshift, peptides), `NC_003977.2` (circular), `NC_001436.1` (genes without CDS, nested peptides) and `NC_002728.1` (Nipah W). Oracle: the CDS and peptide locations and the gene links of the GenBank record of the same accession, and the given phases of later segments equal the derived phases
- **Coding view** (`packages/treetime/src/partition/__tests__/test_coding.rs`): owners and codon positions, also for a CDS inside a longer CDS and for minus-strand and multi-segment CDSs, and the checks of the annotation against the alignment
- **Partition rules**: a rule that names a left-out CDS is an error that repeats the reader's reason (`packages/treetime/src/partition/__tests__/test_resolve_rules.rs`); `partitions: cds` and `codon-positions` on the annotated datasets of `data/` give the partitions of the earlier CDS-only reader (the smoke cases of `dev/smoke.toml`)

## Related

- [kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#partition-rules): the partition rules that read the model
- [kb/proposals/genbank-annotation-reader.md](../proposals/genbank-annotation-reader.md): GenBank input
- [kb/issues/M-ancestral-node-data-annotation-drops-cds-phase.md](../issues/M-ancestral-node-data-annotation-drops-cds-phase.md): the augur node data still writes no phase
- [kb/issues/M-ancestral-translation-annotation-not-checked-against-alignment.md](../issues/M-ancestral-translation-annotation-not-checked-against-alignment.md): the translations do not run the check of the annotation against the alignment
- [kb/proposals/codon-aware-ancestral-reconstruction.md](../proposals/codon-aware-ancestral-reconstruction.md): its section 6 refers here
