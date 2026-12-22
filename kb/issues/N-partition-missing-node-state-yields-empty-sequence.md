# A dense snapshot node without a marginal state gets an empty ancestral sequence

The dense `extract_ancestral_sequence()` returns an empty sequence when an internal node has no marginal state ([packages/treetime/src/partition/marginal/dense/partition.rs#L166-L176](../../packages/treetime/src/partition/marginal/dense/partition.rs#L166-L176)).

A missing node state is a broken invariant. The empty sequence enters the dense snapshot used to check time-tree convergence (`packages/treetime/src/timetree/convergence/sequence_changes.rs#L23`). The sparse snapshot uses `internal_overlays()` instead (`packages/treetime/src/partition/marginal/reconstruction.rs#L278-L293`).

## Fix

Return an internal error that names the node, as the project rule for missing node data requires (crash or fail on a missing key instead of a default).

## Validation

A test removes the marginal state of one node and expects the error instead of an empty sequence.
