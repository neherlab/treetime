# Fitch sequence output ignores cancellation

A cancellation request during sequence output can leave `ancestral --method-anc parsimony` running until it returns success. The result stays correct.

## Locations

- `fn reconstruct_fitch()` checks the token and passes it to Fitch partition construction, then clears the non-root sequences ([plan.rs#L293-L315](../../packages/treetime/src/ancestral/plan.rs#L293-L315))
- `fn ancestral_results()` receives no token ([pipeline.rs#L66](../../packages/treetime/src/ancestral/pipeline.rs#L66)). It calls `fn stream_alignment_sequences()` ([pipeline.rs#L149-L154](../../packages/treetime/src/ancestral/pipeline.rs#L149-L154)), which rebuilds sequences through the preorder walk shared with sparse marginal output ([output.rs#L172-L180](../../packages/treetime/src/partition/history/output.rs#L172-L180))

## Fix direction

Pass the cancel token through sequence output and check it during the preorder walk.

## Validation

Probe: cancel after the first sequence reaches the sink and confirm that the walk returns `CancelledError` before it emits the remaining sequences.
