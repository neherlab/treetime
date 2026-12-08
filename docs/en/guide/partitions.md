---
title: Partitions
description: Split an alignment into partitions by CDS, mature peptide, codon position, non-coding sites, or site ranges, and give each partition its own substitution model.
---

A partition is a set of alignment sites with its own substitution model. All partitions of a run share the tree and the branch lengths. Each partition has its own relative rate (`--partition-rates`), and partitions can share model parameters in [share groups](/guide/share-groups).

Use partitions when parts of the genome evolve differently. For example, the third codon position of a CDS changes faster than the first two positions, and non-coding sites follow another pattern than coding sites.

`ancestral`, `optimize` and `timetree` read partitions. The other commands take each alignment as one partition.

## Alignment items

Each entry of `alignment` (`-a`, `--alignment`) is one alignment item. An item is a path, or a map with these keys:

| Key             | Value                                                                                                |
| --------------- | ---------------------------------------------------------------------------------------------------- |
| `path`          | Aligned FASTA file (required)                                                                        |
| `name`          | Label of the alignment in partition names and messages; left out, the number of the item (1, 2, ...) |
| `annotation`    | GFF3 file with the CDSs and mature peptides of the alignment, in alignment columns                   |
| `reading_frame` | 1, 2 or 3: a coding alignment without annotation (see [Reading frame](#reading-frame))               |
| `partitions`    | A preset or a list of partition rules; left out, the item is one partition                           |

`annotation` and `reading_frame` exclude each other, and both need the alphabet `nuc`. An alignment name has 1 to 64 letters, digits, `.`, `_` and `-`, starts with a letter or a digit, is not only digits, and is unique among the items ignoring letter case. [Annotations](/guide/annotations) describes how TreeTime reads a GFF3 file.

In a config file:

```yaml
alignment:
  - path: aln.fasta.xz
    name: sc2
    annotation: annotation.gff3
    partitions: cds
```

On the command line, `-a` takes one item per flag: a path, or a YAML or JSON map that starts with `{`:

```bash
treetime ancestral -t tree.nwk -a '{path: aln.fasta.xz, annotation: annotation.gff3, partitions: cds}' -O results
```

A run with one alignment can use the shorthands `--annotation` and `--partitions`. They set the keys of the single item. `--partitions` takes a preset, or one rule per flag:

```bash
treetime ancestral -t tree.nwk -a aln.fasta.xz --annotation annotation.gff3 \
  --partitions '{name: ORF1ab, cds: [ORF1a, ORF1b], codon_positions: [[1, 2], [3]]}' \
  --partitions '{cds: each-rest}' -O results
```

With two or more alignments, or when the item already sets the key, a shorthand is an error. Write the keys in the items then.

## Presets

A preset is a name for a fixed list of rules:

- `cds`: one partition per CDS (`[{cds: each}]`)
- `codon-positions`: one partition per codon position (`[{codon_positions: each}]`)

With both presets, the sites outside every CDS form one more partition, `noncoding`, when the alignment has such sites.

## Partition rules

A partition rule selects sites and makes one or more partitions of them. The selecting keys of a rule give its kind:

| Kind            | Selecting keys                         | Sites                                                       |
| --------------- | -------------------------------------- | ----------------------------------------------------------- |
| Coding rule     | `cds`, `peptides` or `codon_positions` | Coding sites, by their CDS, peptide and codon position      |
| Non-coding rule | `noncoding: true`                      | Sites outside every CDS                                     |
| Site rule       | only `sites`                           | The given sites, coding or not                              |
| Fallback rule   | none                                   | Every site that the other rules leave; at most one per item |

All keys of a rule:

| Key                | Value                                                                                     | Left out                              |
| ------------------ | ----------------------------------------------------------------------------------------- | ------------------------------------- |
| `name`             | Name of the partition, or the prefix of the names of a rule that makes several partitions | Built from the rule ([Names](#names)) |
| `cds`              | Axis value over the CDS labels of the annotation                                          | `all` on a coding rule                |
| `peptides`         | Axis value over the mature peptide labels of the selected CDSs; only together with `cds`  | No split by peptide                   |
| `codon_positions`  | Axis value over 1, 2 and 3                                                                | `all` on a coding rule                |
| `noncoding`        | `true`: the sites outside every CDS                                                       | `false`                               |
| `sites`            | Site ranges `a`, `a-b` or `a-b\k` (every k-th site from a to b), numbered from 1          | No restriction                        |
| `model`            | Substitution model of the partitions of the rule                                          | `--model`                             |
| `model_params`     | `key=value` items, as `--model-params`                                                    | See [Models](#models-per-partition)   |
| `gamma_categories` | Number of discrete gamma rate categories K                                                | `--gamma-categories`                  |

On a coding or non-coding rule, `sites` narrows the selection to these sites. Coding and non-coding rules need the `annotation` or the `reading_frame` of the item.

### Axis values

`cds`, `peptides` and `codon_positions` are axes. They take values of one form. A block is a set of values that go into one partition:

| Value           | Blocks                                           |
| --------------- | ------------------------------------------------ |
| `all`           | One block of every value                         |
| `each`          | One block per value                              |
| `rest`          | One block of the values that no other rule names |
| `each-rest`     | One block per value that no other rule names     |
| `[a, b]`        | One block of these values                        |
| `[[a, b], [c]]` | One block per inner list                         |

A rule makes one partition per combination of its blocks. For example, `{cds: [ORF1a, ORF1b], codon_positions: [[1, 2], [3]]}` makes two partitions: the positions 1 and 2 of both CDSs, and the position 3 of both CDSs. At most one axis of a rule takes `rest` or `each-rest`.

A peptide label in `peptides` names the peptide of that label in every CDS of the block. The sites of a CDS outside every peptide form the peptide block `rest`, which `each`, `each-rest` and `rest` reach. In the RefSeq annotation of SARS-CoV-2, the stop codon of ORF1ab lies after nsp16, so it goes to the partition `ORF1ab.rest`.

## Examples

One partition per CDS, and the partition `noncoding`:

```yaml
alignment:
  - { path: aln.fasta.xz, annotation: annotation.gff3, partitions: cds }
```

One partition per codon position, and the partition `noncoding`:

```yaml
alignment:
  - { path: aln.fasta.xz, annotation: annotation.gff3, partitions: codon-positions }
```

ORF1a and ORF1b of SARS-CoV-2 as one group, split into the codon positions 1 and 2 (`ORF1ab.cp12`) and the codon position 3 (`ORF1ab.cp3`); one partition per other CDS (`S`, `ORF3a`, `E`, `M`, ..., `N`); and the non-coding sites in the automatic partition `noncoding`:

```yaml
alignment:
  - path: aln.fasta.xz
    annotation: annotation.gff3
    partitions:
      - name: ORF1ab
        cds: [ORF1a, ORF1b]
        codon_positions: [[1, 2], [3]]
      - cds: each-rest
```

Two named groups of mpox CDSs, the other CDSs together in `other-cds`, and the non-coding sites with the model JC69:

```yaml
alignment:
  - path: aln.fasta.xz
    annotation: annotation.gff3
    partitions:
      - { name: envelope, cds: [OPG161, OPG164, OPG185] }
      - { name: polymerase, cds: [OPG066, OPG105, OPG119] }
      - { name: other-cds, cds: rest }
      - { noncoding: true, model: jc69 }
```

One partition per mature peptide of ORF1ab in the RefSeq annotation of SARS-CoV-2 (the CDS label there is its protein ID), and one partition per other CDS:

```yaml
alignment:
  - path: aln.fasta.xz
    annotation: NC_045512.2.gff3
    partitions:
      - { cds: [YP_009724389.1], peptides: each }
      - { cds: each-rest }
```

Two segments of influenza, each with its own annotation. The partitions are `ha/cp1`, `ha/cp2`, `ha/cp3`, `na/cp12` and `na/cp3`, and the non-coding sites of each file, when the file has some:

```yaml
alignment:
  - { path: ha.fasta.xz, name: ha, annotation: ha.gff3, partitions: codon-positions }
  - { path: na.fasta.xz, name: na, annotation: na.gff3, partitions: [{ codon_positions: [[1, 2], [3]] }] }
```

The SRD06 model on a coding alignment without annotation: codon positions 1 and 2 in one partition, codon position 3 in another:

```yaml
alignment:
  - { path: aln.fasta.xz, reading_frame: 1, partitions: [{ codon_positions: [[1, 2], [3]] }] }
```

## How TreeTime assigns sites

TreeTime resolves the rules of each item in these steps. The order of the rules has no effect on the result.

1. **Ownership**: each coding site belongs to one CDS, its owner: the longest CDS that covers the site, with ties to the lower start, then to the label. The owner gives the site its codon position. Among the peptides of a CDS, the shortest peptide that covers a site owns it. In SARS-CoV-2, ORF1a and ORF1b overlap at site 13468 (the ribosomal frameshift). ORF1a is longer, so it owns the site, which is codon position 3 of ORF1a. ORF9b lies inside N, so N owns all its sites
2. **Explicit rules** take their sites
3. **Rest**: `rest` and `each-rest` take the values of their axis that no other rule names. For example, the rules `{cds: [A], codon_positions: [3]}`, `{cds: [A], codon_positions: rest}` and `{cds: rest}` give A at position 3, A at positions 1 and 2, and every other CDS. A value that other rules name for only part of the other axes of the rule is an error, so a CDS never goes partly into a rest partition
4. **Remaining sites**: the fallback rule takes the sites that are left. Without a fallback rule, on an item with `annotation` or `reading_frame`, the non-coding sites that are left form the partition `noncoding`, and coding sites that are left are an error. On an item without annotation and reading frame, every site that is left is an error
5. **Order**: the partitions of coding and site rules come first, by the first site of their CDS and peptide block, then by codon block, then by name. The non-coding partitions follow, by first site. The items keep their order

### Errors

Each of these problems stops the run with exit code 2 and a message that names the alignment and the rule:

- Two rules select one site
- A CDS or peptide label is not in the annotation. The message names the nearest label and the labels of the file. When the label is a gene name, it names the CDSs of that gene
- A rule names a CDS that the annotation reader left out. The message gives the reason
- A list names only a CDS that owns no site, such as `[ORF9b]`
- A rule selects no site
- A list block of more than 3 CDSs or peptides in a rule without `name`
- A generated name contains `/`, because a CDS or peptide label contains it. Give the rule a `name`
- Two rules of an item have the same `name`, or two partitions have the same full name
- An item with `partitions` in a run that has fewer than 2 partitions

For example, on the SARS-CoV-2 data, a misspelled label, and the ORF1ab rule without a rule for the other CDSs:

```text
error: alignment 1, partition rule 1: CDS 'Orf1a' is not in annotation.gff3; did you mean 'ORF1a'? The file has 12 CDSs: E, M, N, and 9 more
error: alignment 1: no partition rule selects 7853 coding sites, the first at 21563 (CDS 'S', codon position 1): add a rule for them, or 'cds: rest'
```

A CDS that owns no site and that `all`, `each`, `rest`, `each-rest` or a list of several CDSs reaches gives a warning, and the rule makes no partition for it.

## Names

Each partition has a full name, which messages, the run log, the model document and `--shared-params` use:

- With one item, the full name is the name of the partition, such as `ORF1ab.cp3`
- With two or more items, it is `<alignment label>/<name>`, such as `ha/cp1`
- An item without `partitions` is one partition, and its full name is its alignment label

A generated name joins its parts with `.`:

- **CDS part**: the CDS label; a block of 2 or 3 CDSs joins their labels with `+` (`ORF1a+ORF1b`); a `rest` block is `other-cds`; `all` adds no part. The rule `name` replaces the CDS part when the rule has one CDS block, and comes before it when the rule has several: `{name: x, cds: each}` gives `x.S`, `x.N`, ...
- **Peptide part**: the peptide label; 2 or 3 peptides join with `+`; the peptide `rest` block is `rest`; `all` adds no part
- **Codon part**: `cp` and the positions in ascending order (`cp1`, `cp12`); the block of all three positions adds no part

A rule that gives no part takes its `name`, else `noncoding` for a non-coding rule and `coding` for a coding rule. A site rule or a fallback rule without `name` makes a partition without a name; messages label it by its number, such as `partition 3`.

## Models per partition

- `model`: the rule's value, else `--model`
- `model_params`: the rule's list when it has one; it replaces the run's list. Else the run's `--model-params` when the rule sets no `model`, else none. For example, with `--model hky85 --model-params kappa=4`, a rule `{model_params: ["kappa=8"]}` gives κ = 8, and a rule `{model: hky85}` gives the default κ
- `gamma_categories`: the rule's value, else `--gamma-categories`. 1 means no rate variation

Every partition of a rule gets these values. With `timetree --branch-length-mode input`, a rule-level `gamma_categories` above 1 is an error.

## Reading frame

`reading_frame: f` makes the whole alignment one forward CDS without a label: site f and every later site are coding, site f has codon position 1, and the sites before f are non-coding. This is the convention of the `1-.\3` site ranges of BEAST and RAxML partition files. On such an item, `codon_positions` works as with an annotation, `cds` takes only `all`, and `peptides` is an error.

## Check the partitions before a run

`--dry-run` reads the annotations and lists the partitions with their site counts and [share groups](/guide/share-groups), the CDSs of each annotation, and the notes of the annotation reader. It reads no alignment: the site counts come from the `##sequence-region` lines of the annotation. An item without annotation lists its rules; the run reports their site counts at its start.

For the ORF1ab example on `data/sc2/2844`, the dry run prints these lines after the effective settings:

```text
# Partitions:
#   partition 1 'ORF1ab.cp12': rule 1 ('ORF1ab'), CDSs ORF1a, ORF1b, codon positions 1, 2, 14193 sites, no share group
#   partition 2 'ORF1ab.cp3': rule 1 ('ORF1ab'), CDSs ORF1a, ORF1b, codon position 3, 7097 sites, no share group
#   partition 3 'S': rule 2, CDS S, 3822 sites, share group 1
#   partition 4 'ORF3a': rule 2, CDS ORF3a, 828 sites, share group 1
#   ...
#   partition 11 'N': rule 2, CDS N, 1260 sites, share group 1
#   partition 12 'noncoding': non-coding sites that no rule takes, 760 sites, share group 1
# Share group 1: Partitions 'S', 'ORF3a', 'E', 'M', 'ORF6', 'ORF7a', 'ORF7b', 'ORF8', 'N' and 'noncoding' share exchange-rates and frequencies (default: codon positions 1, 2 and 3 of alignment 1)
# Warning: alignment 1: the partition rules make no partition for CDS ORF9b: each of their sites is also covered by a longer CDS, and the longest CDS that covers a site owns it.
```

The CDS table and the notes of the annotation follow, then the planned output files. [Annotations](/guide/annotations) shows the CDS table.

The run log prints each partition with its site count and its count of variable sites: the columns where no one state fits every tip, with gaps and `N` left out and an ambiguity code fitting each of its states. A partition without variable sites gives a warning, because its estimated relative rate goes to the lower end of its range.
