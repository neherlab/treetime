# Show progress within long SPR searches

The [mpox smoke test](../reports/2026-12-29-spr-review.md#mpox-smoke-test) produced no round result for more than three minutes after the initial fit. The debug line in `packages/treetime/src/optimize/run_loop.rs::spr_refinement` is emitted only after `Refined::round` returns. It gives no way to tell how many prunes were examined or whether the walk, selection or application is still active.

Add rate-limited debug progress to `partition/marginal/sparse/rounds.rs`. Report phase, elapsed time, prunes completed and total, candidates so far and the current prune edge. Include counters for reached targets, scored targets and distinct fits where cheap. Emit a final summary even when the batch is empty. Use the same iteration boundaries as [cancellation checks](M-spr-cancellation.md).

Test with a controllable clock or progress sink. A short search should produce no periodic messages. A long one should report monotone counts and identify its current phase. Verify the same choices and score with logging disabled and enabled. Keep per-edge formatting out of the normal path.
