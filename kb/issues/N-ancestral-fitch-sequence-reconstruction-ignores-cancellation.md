# Fitch sequence reconstruction ignores cancellation

`ancestral --method-anc parsimony` does not check the cancel token while it reconstructs the ancestral sequences. A cancel that arrives in this step lets the run finish and return success. The result stays correct.

## Locations

- `fn reconstruct_fitch()` checks the token at its start and passes it to the construction of the Fitch partitions, but calls `ancestral_reconstruction_fitch(graph, &mut partitions)` without the token ([packages/treetime/src/ancestral/plan.rs#L311-L327](../../packages/treetime/src/ancestral/plan.rs#L311-L327))
- `fn ancestral_reconstruction_fitch()` walks every node in preorder and every partition with no check ([packages/treetime/src/ancestral/fitch.rs#L8-L16](../../packages/treetime/src/ancestral/fitch.rs#L8-L16))
- The marginal path has a `checkpoint(cancel, stages, "Reconstructing sequences", 0.6)` before its sequence step ([packages/treetime/src/ancestral/plan.rs#L346](../../packages/treetime/src/ancestral/plan.rs#L346))

## Fix direction

Pass the cancel token to `fn ancestral_reconstruction_fitch()` and check it during the preorder walk, and report the stage as the marginal path does.

## Validation

Probe: run the Fitch reconstruction with a token that is already cancelled and confirm that it returns `CancelledError`.
