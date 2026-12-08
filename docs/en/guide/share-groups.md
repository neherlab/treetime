---
title: Share groups
description: Which partitions fit model parameters together, the default groups, and how to set groups with --shared-params.
---

A share group is a set of [partitions](/guide/partitions) that fit some model parameters together. The fit of a shared parameter uses the substitutions of all members, so small partitions get stable estimates. Each partition keeps its own relative rate μ, and all partitions share the tree and the branch lengths.

The parameters that a group can share:

- `exchange-rates`: one set of exchange rates W. Each member scales W so that its rate matrix has mean rate 1 under its own frequencies. Members need the model `infer`
- `frequencies`: one set of equilibrium frequencies π. Members need the model `infer`
- `gamma-shape`: one gamma shape α. Each member needs 2 or more gamma rate categories (`gamma_categories`); members can have different models

`ancestral`, `optimize` and `timetree` use share groups, also with segment alignments. With `timetree --branch-length-mode input`, only the default groups apply.

## Default groups

Without `--shared-params`, TreeTime groups the partitions of each alignment item by the codon positions that they hold. Partitions with the model `infer` and the same codon-position set share `exchange-rates` and `frequencies`, and also `gamma-shape` when each member has 2 or more rate categories. A group needs 2 or more members.

The codon-position set of a partition:

- A partition of a coding rule holds the positions of its codon block: {1, 2, 3} when the rule has no codon split, {3} for `codon_positions: [3]`
- A non-coding partition, also the automatic `noncoding`, holds {1, 2, 3}
- A partition of a site rule, of the fallback rule, or of an item without `partitions` holds no set and shares nothing

This gives these defaults:

| Partitions                               | Default groups                                          |
| ---------------------------------------- | ------------------------------------------------------- |
| Preset `cds`                             | One group of all CDS partitions and `noncoding`         |
| Preset `codon-positions`                 | No group                                                |
| CDS groups split by codon position       | One group per codon block, such as all `cp3` partitions |
| Site ranges, or several whole alignments | No group                                                |

The reason: the CDSs of one genome share the mutation process, so one exchange-rate matrix fits them all, while the codon positions differ in their pattern of change, so each codon block gets its own matrix.

The groups never cross alignment items: with two items, each item has its own default groups.

## Set the groups

`--shared-params` (config key `shared_params`) replaces every default group. It needs marginal reconstruction, so it is an error with `--method-anc parsimony` and with `timetree --branch-length-mode input`. It is repeatable, with one group per flag. A value is one of:

- `none`: no group. It must be the only value
- A comma-separated list of parameters, such as `exchange-rates,frequencies`: one group of every partition with the model `infer`. It must be the only group
- A YAML or JSON map with the keys `partitions` (the members) and `params` (the shared parameters)

A member reference is one of:

- A full partition name, such as `ORF1ab.cp3`, or `sc2/ORF1ab.cp3` with two or more items
- An alignment label: every partition of that item
- A rule name: every partition of that rule, written `<alignment label>/<rule name>` with two or more items

Example: the third codon positions of ORF1ab and S share their exchange rates and frequencies, and the other partitions fit their own models:

```bash
treetime optimize -t tree.nwk -a aln.fasta.xz --annotation annotation.gff3 \
  --partitions '{name: ORF1ab, cds: [ORF1a, ORF1b], codon_positions: [[1, 2], [3]]}' \
  --partitions '{cds: [S], codon_positions: each}' \
  --partitions '{cds: rest}' \
  --shared-params '{partitions: [ORF1ab.cp3, S.cp3], params: [exchange-rates, frequencies]}' \
  -O results
```

The same groups in a config file:

```yaml
shared_params:
  - partitions: [ORF1ab.cp3, S.cp3]
    params: [exchange-rates, frequencies]
```

Each of these problems stops the run with exit code 2:

- A group with fewer than 2 members, or groups that overlap
- A group without parameters
- `exchange-rates` or `frequencies` on a member whose model is not `infer`
- `gamma-shape` on a member with fewer than 2 gamma rate categories
- A reference that matches two different sets of partitions, such as a rule named `ORF1ab` that makes two partitions beside a CDS labelled `ORF1ab`. Rename the rule or the alignment

## Groups in the run log and the model document

The run log prints one line per group with the reason for it, for example:

```text
Partitions 'ORF1ab.cp3' and 'S.cp3' share exchange-rates, frequencies and gamma-shape (default: codon position 3 of alignment 'sc2')
```

`--dry-run` lists the groups with the partitions. The model document (`--output-model`) records the groups by partition number. `ancestral --model-file` reads them back and writes them unchanged into its own model document; it fits no parameter, because the document gives every model.
