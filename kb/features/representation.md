# Representation and Partition System

## Partitions

- [x] PartitionFitch (Fitch parsimony, sparse storage)
- [x] PartitionMarginalDense (full probability vectors at all positions)
- [x] PartitionMarginalSparse (individual profiles at variable positions, [shared profiles with counts at fixed positions](../../packages/treetime/src/partition/marginal/sparse/backward.rs#L276-L299))
- [x] PartitionMarginalDiscrete (discrete trait states for mugration)
- [x] Marginal pass trait (`MarginalPasses`, shared by dense, sparse, and discrete partitions)
- [x] Partition set: partitions as sets of sites of the `--alignment` files, one per file by default or one per partition of the `partitions` rules of an alignment item, each with its own model; one representation per run (`enum PartitionSet`, [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md))
- [x] Partition entries with site ranges `a`, `a-b` and `a-b\k` (1-based, the syntax of RAxML-NG partition files and NEXUS charsets) and a model per entry; every site of a file belongs to one entry, and each model must fit the alphabet, also without entries
- [x] Assembly of a split alignment back to file coordinates: sequences, ambiguity codes, substitutions, and indel events counted once per file ([kb/algo/partition-assembly.md](../algo/partition-assembly.md))
- [x] Partition rules of an alignment item: GFF3 supplies CDS groups, mature peptides, codon positions and non-coding sites. The longest CDS owns overlapping sites and codon positions come from the phase. A [reading frame](../../packages/treetime/src/partition/coding.rs#L71-L94) defines a single CDS without peptides. Site ranges need neither. Presets: `cds` and `codon-positions` ([kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md), section "Partition rules"; annotation reading: [kb/decisions/annotation-interpretation.md](../decisions/annotation-interpretation.md))

## Payloads

- [x] Dense state (`DenseNodeState`, edge messages, `DenseSeqDistribution`)
- [x] Sparse state (`SparseNodeObs`, `SparseNodeState`, `SparseEdgeObs`, `SparseSeqDistribution`)
- [x] Node and edge data outside the graph, in maps keyed by `GraphNodeKey` and `GraphEdgeKey` (time distributions, branch distributions, messages: [kb/decisions/graph-topology-only-value-pipeline.md](../decisions/graph-topology-only-value-pipeline.md))

## Operations

- [x] Mutation composition (edge merge: A5G + G5T = A5T with cancellation)
- [x] [Sparse edge inversion](../../packages/treetime/src/partition/marginal/sparse/reroot.rs#L154-L174) reverses Fitch substitutions and indels
- [x] [Rerooting](../../packages/treetime/src/partition/set.rs#L177-L182) resets dense and sparse edge messages. Sparse partitions also split and merge edge observations and derive the new root sequence. The [next marginal update](../../packages/treetime/src/optimize/pipeline.rs#L447-L453) recomputes messages

## Architecture

- [x] Dense/sparse architecture ([kb/decisions/sequence-representation-dense-sparse.md](../decisions/sequence-representation-dense-sparse.md))
- [x] Partition system ([kb/decisions/partition-system-architecture.md](../decisions/partition-system-architecture.md))
- [x] Graph-based phylogenetic representation ([kb/decisions/graph-based-phylogenetic-representation.md](../decisions/graph-based-phylogenetic-representation.md))
