# Partition sequence state is exposed as `seq.sequence`

`DenseNodeState.seq` and `FitchNodeData.seq` hold `DenseSeqInfo` and `FitchSeqInfo`, whose actual character storage is named `sequence` [packages/treetime/src/partition/storage/dense.rs#L10-L14](../../packages/treetime/src/partition/storage/dense.rs#L10-L14), [packages/treetime/src/partition/storage/dense.rs#L60-L67](../../packages/treetime/src/partition/storage/dense.rs#L60-L67), [packages/treetime/src/partition/storage/sparse.rs#L403-L405](../../packages/treetime/src/partition/storage/sparse.rs#L403-L405), [packages/treetime/src/partition/storage/sparse.rs#L430-L437](../../packages/treetime/src/partition/storage/sparse.rs#L430-L437). The sparse marginal state `SparseNodeState` stores `map_changes` instead of a sequence and does not have the problem [packages/treetime/src/partition/storage/sparse.rs#L64-L68](../../packages/treetime/src/partition/storage/sparse.rs#L64-L68).

## Evidence

Call sites consequently use `node.seq.sequence` in the Fitch partition, the dense marginal partition, the shared marginal pass, and tests. The neighboring indel-interval fields (`gaps`, `unknown`, `non_char`, `variable_indel`) and, in `FitchSeqInfo`, the composition and the Fitch state distribution show that the outer field represents a bundle of sequence reconstruction state rather than a `Seq` value. The short name creates both stuttering and a false type cue.

Readers repeatedly have to infer which layer of sequence state is being accessed.

## Required vocabulary

Rename the outer field for its complete role, such as `sequence_state`, while retaining `sequence` for the actual character sequence. Dense and Fitch structures must use the same concept name.

## Validation

- Semantic impact analysis covers field construction, destructuring, and macro-generated access.
- Dense and Fitch whole-structure tests confirm a naming-only change.
- Documentation distinguishes alignment input, reconstructed sequence, probability profile, and per-node sequence state.
