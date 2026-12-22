# Unified input format support for analysis commands

## Motivation

The [tree reader](../../packages/treetime-io/src/tree.rs) accepts Newick and Nexus. Commands that also take a separate alignment must match its sequences to tree nodes by name.

Unified formats bind sequence data to the tree structure:

- Auspice JSON: edge mutations plus optional root sequence
- UShER MAT (protobuf): edge mutations in preorder traversal
- PhyloXML: per-clade sequence elements

TreeTime has parsers for MAT (`packages/util-usher-mat`) and PhyloXML (`packages/util-phyloxml`), and Auspice types in `packages/treetime-io`. The analysis tree reader does not use them to construct partitions.

## Proposal

Allow analysis commands to accept unified input formats directly. When a unified format is provided, populate partitions from the embedded sequence/mutation data without name matching.

### Input paths

Three input paths converge to the same internal representation:

1. Newick or Nexus + FASTA (existing): parse tree, parse sequences, match by name, populate partitions
2. Unified format (proposed): parse tree with embedded data, populate partitions directly
3. Newick + sparse alignment (proposed): parse tree, parse per-sample differences from a reference (VCF, MAPLE, Nextclade NDJSON), match by name, populate sparse partitions without a dense alignment

The unified path can avoid name matching for embedded observations. [kb/proposals/io-format-coverage.md](io-format-coverage.md) ranks the formats for each path.

### Format capabilities

| Format         | Tree | Branch lengths | Mutations  | Full sequences | Root sequence |
| -------------- | ---- | -------------- | ---------- | -------------- | ------------- |
| Newick + FASTA | yes  | yes            | no         | yes (separate) | no            |
| Auspice JSON   | yes  | via div        | partial    | no             | optional      |
| UShER MAT      | yes  | optional       | partial    | no             | may need a reference |
| PhyloXML       | yes  | yes            | unresolved | yes (embedded) | no            |

Reconstruction from mutations requires a known root and complete changes at every site of interest.

## Implementation approach

### Input format detection

Add a shared `--input-format` flag to analysis commands. Auto-detect from file extension when not specified.

### Unified format readers

Parse embedded observations and metadata before constructing partitions. Preserve missing branch lengths separately from explicit zero lengths.

### Sequence derivation for mutation-based formats

For Auspice and MAT inputs, derive full sequences by traversing from root:

1. Establish the root sequence from the input or a supplied reference and root changes
2. For each node, apply accumulated mutations along path from root
3. Populate observations only where the input establishes the sequence

This allows marginal reconstruction algorithms to operate on the derived sequences.

### Sparse-native mode

For workflows that only need mutations (not full probability distributions), operate directly on the mutation representation without deriving full sequences. This matches how UShER processes pandemic-scale datasets.

## Interaction with existing proposals

- [kb/decisions/multi-format-tree-io.md](../decisions/multi-format-tree-io.md): formats that v1 reads and writes, and the parsers that no command uses yet

## Open questions

1. Should unified format input be a separate flag (`--input-format auspice`) or inferred from file extension?

2. For mutation-based formats without explicit root sequence, what is the fallback? Require `--root-sequence` flag?

3. Should output format match input format by default? If input is Auspice, should output also be Auspice with updated annotations?

4. How to handle format-specific metadata (Auspice colorings, MAT clade annotations) through the analysis pipeline?

## Recommended complete design

The production design should combine all of the following:

- Index Newick-plus-FASTA input by validated unique names and report duplicate or missing mappings precisely.
- Parse each unified format into a typed representation whose preservation and unsupported-state contracts are explicit before constructing partitions.
- Support indexed or memory-mapped sequence access so the same input contract remains usable for datasets that do not fit in memory.

These capabilities share the same typed partition-construction boundary. None substitutes for the others.

## Related issues

- [kb/issues/M-io-auspice-tree-input-unavailable-for-analysis.md](../issues/M-io-auspice-tree-input-unavailable-for-analysis.md)
- [kb/issues/N-io-large-dataset-memory-constraint.md](../issues/N-io-large-dataset-memory-constraint.md)
- [kb/issues/N-io-multi-segment-genome-input.md](../issues/N-io-multi-segment-genome-input.md)
- [kb/issues/N-io-usher-mat-input-not-wired.md](../issues/N-io-usher-mat-input-not-wired.md)
- [kb/issues/N-io-maple-alignment-input-unsupported.md](../issues/N-io-maple-alignment-input-unsupported.md)
- [kb/issues/N-io-nextclade-ndjson-input-unsupported.md](../issues/N-io-nextclade-ndjson-input-unsupported.md)
- [kb/issues/M-io-vcf-input-output-unimplemented.md](../issues/M-io-vcf-input-output-unimplemented.md)

## Related documentation

- [kb/decisions/multi-format-tree-io.md](../decisions/multi-format-tree-io.md) - current format readers and writers
- [kb/decisions/partition-system-architecture.md](../decisions/partition-system-architecture.md) - target internal representation
