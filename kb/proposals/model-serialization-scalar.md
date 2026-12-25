# Export of scalar GTR models to PAML and RAxML-NG formats

## Motivation

TreeTime v1 writes its substitution models as a JSON model document (`--output-model`), and `ancestral --model-file` reads that document back ([kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md)). Other phylogenetics tools do not read this document. An export of W and π in the formats that those tools read would let a user apply a model that TreeTime fitted in IQ-TREE, PhyML or RAxML-NG.

> **Status:** This proposal is not ready for implementation. The external-format contracts are unapproved decisions, and each format needs a check against a pinned version of the consuming tool.

## Prior art

Surveyed in the [substitution model serialization formats report](../reports/substitution-model-serialization-formats.md).

### PAML triangular format

Common format for empirical amino-acid exchangeability matrices: lower-triangular $W$ followed by equilibrium frequencies. Nucleotide support and exact parser contracts vary by tool and must be verified independently. The format does not store $\mu$.

Example (nucleotide GTR, 4 states):

```
1.200000
2.500000 0.900000
0.800000 3.100000 0.700000

0.298300 0.183600 0.196300 0.321800
```

6 exchangeability values (AC, AG, CG, AT, CT, GT in lower-triangle row order), blank line, 4 frequencies (A, C, G, T).

### RAxML-NG model string

Single-line format with inline parameter values. `+FO` requests maximum-likelihood frequency optimization and takes no values; user-supplied frequencies use `+FU{...}`. Gamma-shape or FreeRate parameters describe among-site rate heterogeneity and are not TreeTime's scalar $\mu$.

Example:

```
GTR{0.200/1.000/2.000/4.000/7.000/1.000}+FU{0.280/0.220/0.230/0.270}
```

## Proposed exports

### PAML-compatible export

Export $W$ and $\pi$ of each partition in PAML triangular format, so that IQ-TREE, PhyML and RAxML-NG can read TreeTime's fitted models as custom matrices. PAML format does not store $\mu$: the tools that read it absorb the rate into their branch lengths.

### RAxML-NG-compatible model string

Export each partition as one model string:

```
GTR{1.200/2.500/0.800/0.900/3.100/0.700}+FU{0.298/0.184/0.196/0.322}
```

Rate order: AC/AG/AT/CG/CT/GT (upper triangle, row-major). The string can be passed as `--model` to RAxML-NG, and one string per partition fits a RAxML-NG partition file whose site ranges come from the `site_ranges` of the model document.

## Design notes

- PAML export for cross-tool use: the triangular format is the only format that several tools accept. It loses $\mu$, so it serves the exchange of W and π only
- RAxML-NG string export for partition workflows: the strings, with the site ranges of the model document, give a RAxML-NG partition file of the partitions of a TreeTime run
- The JSON model document stays the source of both exports, so the exports need no second fit and no second set of units

## Impact

- Provides PAML and RAxML-NG interoperability for scalar models
- Pairs with the [site-specific serialization proposal](model-serialization-site-specific.md), which covers the export of site-specific models

## Validation plan

- External-format tests: validate each claimed format against pinned versions of the consuming tool and compare the resulting normalized rate matrices, rather than relying on manual parser acceptance

## Related

- [kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md) - the JSON model document and its reader
- [Serialization format for site-specific model parameters](model-serialization-site-specific.md) - sibling proposal for per-site models
- [Substitution model serialization formats report](../reports/substitution-model-serialization-formats.md) - format survey
- [Auto-partitioning report](../reports/auto-partitioning.md) - design recommendation R5
- [Multi-partition config file proposal](config-file-multi-partition.md) - per-partition model assignment references serialized models
- [kb/issues/M-gtr-fitted-model-export-limited-to-json.md](../issues/M-gtr-fitted-model-export-limited-to-json.md) - the open work item
