# Configuration file format for multi-partition analysis

## Motivation

The `alignment` setting of ancestral, optimize and timetree supports per-file partition rules and models ([kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md)). These commands also accept different segment trees ([kb/issues/N-io-multi-segment-genome-input.md](../issues/N-io-multi-segment-genome-input.md)). A `pipeline` file can run several commands in sequence (`packages/app-cli/src/cli/pipeline/runner.rs`). Joint inference across data types remains open.

## Use cases

### Mixed data types

Phylogeographic analysis combines nucleotide sequences (4-state alphabet, GTR model) with discrete location traits (variable-size alphabet, symmetric or asymmetric rate matrix). The `mugration` command handles location separately from `ancestral`/`timetree`. A unified config would enable joint inference.

### Per-partition model specification

Different genome regions evolve under different substitution models. Protein-coding regions may use codon models or amino acid models, while non-coding regions use nucleotide models. Each partition needs its own model assignment. The run has one alphabet. Codon models and amino-acid partitions next to nucleotide partitions remain open.

## Prior art

### NEXUS SETS block

The NEXUS file format (Maddison, Swofford, and Maddison 1997, https://doi.org/10.1093/sysbio/46.4.590) defines `CHARSET` and `CHARPARTITION` commands for specifying data subsets:

```
#nexus
begin sets;
  charset gene1 = 1-500;
  charset gene2 = 501-1200;
  charpartition mine = GTR+G:gene1, HKY+I:gene2;
end;
```

MrBayes (Ronquist and Huelsenbeck 2003, https://doi.org/10.1093/bioinformatics/btg180) popularized NEXUS charsets for mixed-model Bayesian partitioned analysis. PartitionFinder (Lanfear et al. 2012, https://doi.org/10.1093/molbev/mss020) automates partition scheme selection.

### IQ-TREE partition modes

IQ-TREE 2 (Minh et al. 2020, https://doi.org/10.1093/molbev/msaa015) supports three partition modes: edge-linked proportional (`-spp`), edge-linked equal (`-q`), and edge-unlinked (`-sp`). Terrace-aware search (Chernomor, von Haeseler, and Minh 2016, https://doi.org/10.1093/sysbio/syw037) handles partitioned data with missing taxa.

### RAxML-NG partition format

```
GTR+G, gene1 = 1-500
HKY+I, gene2 = 501-1200
```

Column-range-based partitioning of a concatenated alignment. Kozlov et al. 2019, https://doi.org/10.1093/bioinformatics/btz305.

### BEAST XML

Full model hierarchy in XML: sequence data, substitution models, clock models, tree priors, operators. Complete but verbose. Drummond and Rambaut 2007, https://doi.org/10.1186/1471-2148-7-214.

## Proposed design

Extend the per-command configuration to describe a mixed analysis:

- Partition list: each with alignment path, alphabet, substitution model
- Shared parameters: tree path, clock model, coalescent model
- Output specification

This leverages the existing v1 partition architecture (`enum PartitionSet` of dense or sparse partitions) which already supports multiple partitions on the same tree.

## Implementation pointers

- Which settings should a joint analysis share across sequence and trait partitions? Separate pipeline steps fit their models independently.
- Edge-linked vs edge-unlinked partitions: should partitions share branch lengths (proportional scaling) or have independent branch lengths? IQ-TREE supports both via `-q` (linked) and `-sp` (unlinked). All partitions currently share the branch lengths, with one relative rate per partition (proportional scaling, as IQ-TREE `-p`).

## Related

### Known issues

- [kb/issues/N-io-sequence-name-matching-unreliable.md](../issues/N-io-sequence-name-matching-unreliable.md) -- config file could include explicit name mappings
- [kb/issues/N-io-large-dataset-memory-constraint.md](../issues/N-io-large-dataset-memory-constraint.md) -- config could specify lazy loading options
- [kb/issues/N-io-multi-segment-genome-input.md](../issues/N-io-multi-segment-genome-input.md) -- remaining limits on segment graphs

### Proposals

- [unified-input-format-support.md](unified-input-format-support.md) -- alternative input path via Auspice/MAT/PhyloXML

## References

1. <a id="ref-1"></a> Maddison, David R., David L. Swofford, and Wayne P. Maddison. 1997. "NEXUS: An Extensible File Format for Systematic Information." _Systematic Biology_ 46(4):590-621. https://doi.org/10.1093/sysbio/46.4.590
2. <a id="ref-2"></a> Ronquist, Fredrik, and John P. Huelsenbeck. 2003. "MrBayes 3: Bayesian Phylogenetic Inference under Mixed Models." _Bioinformatics_ 19(12):1572-1574. https://doi.org/10.1093/bioinformatics/btg180
3. <a id="ref-3"></a> Lanfear, Robert, Brett Calcott, Simon Y. W. Ho, and Stephane Guindon. 2012. "PartitionFinder: Combined Selection of Partitioning Schemes and Substitution Models for Phylogenetic Analyses." _Molecular Biology and Evolution_ 29(6):1695-1701. https://doi.org/10.1093/molbev/mss020
4. <a id="ref-4"></a> Chernomor, Olga, Arndt von Haeseler, and Bui Quang Minh. 2016. "Terrace Aware Data Structure for Phylogenomic Inference from Supermatrices." _Systematic Biology_ 65(6):997-1008. https://doi.org/10.1093/sysbio/syw037
5. <a id="ref-5"></a> Minh, Bui Quang, Heiko A. Schmidt, Olga Chernomor, Dominik Schrempf, Michael D. Woodhams, Arndt von Haeseler, and Robert Lanfear. 2020. "IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era." _Molecular Biology and Evolution_ 37(5):1530-1534. https://doi.org/10.1093/molbev/msaa015
6. <a id="ref-6"></a> Kozlov, Alexey M., Diego Darriba, Tomas Flouri, Benoit Morel, and Alexandros Stamatakis. 2019. "RAxML-NG: A Fast, Scalable and User-Friendly Tool for Maximum Likelihood Phylogenetic Inference." _Bioinformatics_ 35(21):4453-4455. https://doi.org/10.1093/bioinformatics/btz305
7. <a id="ref-7"></a> Drummond, Alexei J., and Andrew Rambaut. 2007. "BEAST: Bayesian Evolutionary Analysis by Sampling Trees." _BMC Evolutionary Biology_ 7:214. https://doi.org/10.1186/1471-2148-7-214
