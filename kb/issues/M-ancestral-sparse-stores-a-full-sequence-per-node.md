# Sparse reconstruction stores a full sequence per node

## Status

The sparse marginal partition keeps only the root's sequence (`fn into_marginal_sparse()`). Its passes read node states along the path to the root (`struct PathStates`), and readers that need a whole sequence rebuild it from the edge events (`fn fitch_sequence()`); see "Node sequences" in [kb/algo/ancestral.md](../algo/ancestral.md#sparse-marginal-design). Peak resident memory of `ancestral`, release builds with the decay of freed pages off (`MALLOC_CONF=dirty_decay_ms:0,muzzy_decay_ms:0`), before this work (`b180bf629^`) and after: `mpox/clade-ii/2000` 1976 MB and 1043 MB, `sc2/5100` 1042 MB and 712 MB, at equal run time; outputs are byte-identical.

Full sequences per node remain in:

- **The node-data output with `--node-data-sequences`**: `AncestralSeqSink` in [packages/app-commands/src/commands/ancestral/run.rs](../../packages/app-commands/src/commands/ancestral/run.rs) then collects the full sequence of every node for the per-node `sequence` field of the augur node-data JSON; about 870 MB of the 1.48 GB live at the peak of `mpox/clade-ii/2000` in a jemalloc heap profile. By default the field is left out ([kb/decisions/ancestral-node-data-without-node-sequences.md](../decisions/ancestral-node-data-without-node-sequences.md))
- **The timetree convergence snapshot**: `fn capture_ancestral_states()` keeps, per iteration, a `SeqOverlay` of every internal node over its rebuilt Fitch sequence, so one full sequence per internal node
- **The Fitch partition from an alignment**: `FitchSeqInfo::sequence` holds a sequence per node during the Fitch passes; the native builder already builds its Fitch partition without them ([N-build-holds-the-whole-alignment-in-memory.md](N-build-holds-the-whole-alignment-in-memory.md))

The text below describes the state before this change.

## Symptom

The sparse backend materializes one full-length `Seq` for every node in `SparseNodeState::sequence` ([packages/treetime/src/partition/storage/sparse.rs](../../packages/treetime/src/partition/storage/sparse.rs)), and during partition construction in `FitchSeqInfo::sequence`. Storage is `O(N * L)` in node count and alignment length, which is the cost the sparse representation exists to avoid for probability vectors.

On `data/sc2/5100` (10199 nodes, L = 29903): 305 MB of per-node sequences, against 0.21 MB for all 26300 edge substitutions and 1.95 MB for all missing-data ranges.

The marginal forward pass keeps a node's sequence when it rebuilds it unchanged, and the timetree convergence snapshot (`fn capture_ancestral_states()` in [packages/treetime/src/timetree/convergence/sequence_changes.rs](../../packages/treetime/src/timetree/convergence/sequence_changes.rs)) shares the node sequences and stores only the states inferred at variable positions, so neither adds a second set of sequences.

## Reproduction

Run `ancestral` on `data/sc2/5100` and measure peak RSS, or compute the accounting directly: node count times alignment length against the sum of the per-edge mutation lists and per-node range tracks.

## Impact and scope

Memory, not correctness. It bounds the alignment length and tree size the sparse path can handle, and the ratio worsens with alignment length at fixed divergence - exactly the regime the sparse backend targets. Dense is unaffected, since its `(L, K)` profiles dominate regardless.

## Root cause

The stored sequences are redundant with data already held elsewhere. A node's sequence is determined by the root sequence, the substitutions and indels on the path to it, and its own missing-data mask.

This was verified per edge on `data/sc2/5100`: across all 10198 edges there are no reported substitutions that are not actual differences, and no positions differing between parent and child with both endpoints canonical that lack a reported substitution. Every unreported difference has `N`, `-`, or an IUPAC code at one end, and each of those is carried by a track that is already stored. The "parent masked, child canonical" case that would lose a substitution is unreachable, because an internal node's `non_char` is the intersection of its children's.

## Fix approach

See the proposal [Mutation-first sequence representation](../proposals/mutation-first-sequence-representation.md) for the design axes, staging and validation plan. The open axes are the random-access `PartitionBranchOps::node_sequence` accessor, `--sample-from-profile=all` (whose realization is not compressible), and whether the augur per-node `sequence` field can be gated behind a flag.
