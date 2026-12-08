---
title: Annotations
description: How TreeTime reads a GFF3 genome annotation into CDSs and mature peptides, which rows it uses, and what it does with incomplete or inconsistent records.
---

The `annotation` of an alignment item is a GFF3 file whose positions are columns of the alignment. TreeTime reads it into a list of CDSs, each with its segments, strand, reading frame and mature peptides. [Partition rules](/guide/partitions) select sites by these CDSs, and `ancestral --translations` translates them.

TreeTime reads annotations from NCBI RefSeq, Nextstrain and Nextclade datasets without manual edits wherever the file determines every coding site. When a record is incomplete or inconsistent, TreeTime leaves out that one CDS or peptide with a warning and reads the others. [kb/decisions/annotation-interpretation.md](https://github.com/neherlab/treetime/blob/rust/kb/decisions/annotation-interpretation.md) gives the reason for each rule.

## Input format

TreeTime reads GFF3 only. A GenBank or GTF file stops the run with an error that names the fix: use the GFF3 file of the same record. NCBI gives the GFF3 file of a record beside its GenBank file.

TreeTime reads these row types and ignores the others:

| Type                           | Use                                                                         |
| ------------------------------ | --------------------------------------------------------------------------- |
| `region`                       | `Is_circular=true` marks a circular sequence                                |
| `gene`                         | Gene names for display and hints; a CDS in a sequence without `CDS` rows    |
| `mRNA`, `transcript`           | Link from a CDS to its gene through `Parent`                                |
| `CDS`                          | The coding sequences; rows with one `ID` form one CDS with several segments |
| `mature_protein_region_of_CDS` | Mature peptides of a CDS                                                    |

The `##sequence-region` lines give the length of each sequence. `--dry-run` uses them for the site counts, and a circular sequence needs one.

Attribute values are trimmed, and one pair of double quotes is removed, so `gene_name="HA"` and ` gene_name=HA` both give `HA`.

## CDSs

- `CDS` rows describe the CDSs of their sequence. A `gene` row becomes a CDS only in a sequence without `CDS` rows, and only when the gene has one row, a strand `+` or `-`, a length divisible by 3, no `exception`, a biotype `protein_coding` or none, and no `pseudo=true`. TreeTime makes no CDS from `mRNA`, `transcript` or `exon` rows
- **Label**: the first of the attributes `Name`, `name`, `Alias`, `alias`, `standard_name`, `old-name`, `Gene`, `gene`, `gene_name`, `locus_tag`, `product`, `gene_synonym`, `gb-synonym`, `acronym`, `gb-acronym`, `protein_id` and `ID`. When two CDSs have the same name, each takes its `ID` as label. Partition rules and translation file names use the label
- **Gene**: a CDS links to its gene through `Parent`, also through an `mRNA` or `transcript` row. When `Parent` links it to no gene, the `gene` or `gene_name` attribute links it to the gene of that name when exactly one gene of its sequence has the name. The gene is for display, for the augur node data and Auspice, and for the hint when a rule names a gene instead of a CDS
- **Strand**: a strand `.` takes the strand of the one parent of the CDS. Without a single parent with a strand, TreeTime leaves out the CDS
- **Phase**: the phase of the first segment is used as given. A phase `.` there reads as 0 with a note, except on a CDS that is partial at its 5' end (`partial=true` with `start_range`), which TreeTime leaves out, because the file leaves its reading frame open. The phases of the later segments come from the lengths of the segments before them, and a given phase that contradicts them leaves out the CDS
- **Length**: the coding length after the first phase must be divisible by 3, except on a CDS that is partial at its 3' end
- **Circular genomes**: a CDS across the origin needs `Is_circular=true` on the `region` row of its sequence and a `##sequence-region` line. Both GFF3 forms read in the 5' to 3' order: one row that ends past the sequence end, or two rows on both sides of the origin

## Mature peptides

A `mature_protein_region_of_CDS` row is a mature peptide of a CDS. It takes the reading frame of that CDS and attaches to it through `Parent`. Without `Parent`, it attaches to the one CDS on its strand that contains it in frame, with a note; such a peptide needs the strand `+` or `-` on every row. TreeTime leaves out a peptide whose parent is not a CDS of the file or was left out, that has several parents or no parent that the file determines, that lies on another sequence or strand than its CDS, that lies outside the coding sites of its CDS, or that does not start at the first base of a codon.

## Notes and warnings

The reader records each deduction and each rejection as a note:

| Note                                                      | Level   |
| --------------------------------------------------------- | ------- |
| CDS made from a gene row (the sequence has no `CDS` rows) | info    |
| Gene not made into a CDS, with the failed check           | warning |
| Gene without CDS, read as non-coding                      | info    |
| Phase `.` on the first segment read as 0                  | info    |
| Phase `.` on a later segment read from the lengths        | info    |
| Strand `.` read from the parent                           | info    |
| CDS left out, with the reason and the fix                 | warning |
| Peptide without `Parent` attached by containment          | info    |
| Peptide left out, with the reason                         | warning |

A run prints each warning as a run warning, and one line per kind of info note with the count and the first example. `--dry-run` prints the table of CDSs (label, gene, segments, strand, phase source, origin, peptides) and every note, so a user can check an annotation before a run:

```text
# CDSs of annotation.gff3:
#   E: gene E, strand +, 26245..26472 phase 0 from the file, from CDS rows
#   M: gene M, strand +, 26523..27191 phase 0 from the file, from CDS rows
#   N: gene N, strand +, 28274..29533 phase 0 from the file, from CDS rows
#   ORF1a: gene ORF1a, strand +, 266..13468 phase 0 from the file, from CDS rows
```

A partition rule or `--cds-selection` that names a CDS that the reader left out stops the run with the reason of the reader. The other CDSs stay available. When `ancestral --translations` takes its CDSs from the annotation and the reader left out every CDS, the run stops and lists each CDS with its reason.
