# Require an actual likelihood increase before accepting an SPR batch

The CLI promises to keep moves only when the tree gains. At `3e03a8b68` the [six-tip example](../reports/2026-12-29-spr-review.md#six-tip-reproduction) accepts a loss of 0.000293 in cycle 1 round 5 with `--spr-min-gain=-1`. Losses recur in rounds 7 and 9. The command exits successfully.

In `packages/treetime/src/partition/marginal/sparse/rounds.rs`, `candidates` compares predicted gain with the user threshold. `accept_by_halving` requires only `realised >= best.gain - tolerance`. The default threshold and tolerance are both 0.001, so a finite default candidate implies a positive floor. Even a valid threshold of zero removes that protection. For a predicted gain of 0.0004 the test accepts −0.0005. This last example is arithmetic, not an observed default run.

Reject negative and nonfinite thresholds in `optimize/pipeline.rs::check_params` for all callers. Independently require finite positive realised gain alongside the prediction check. On failure keep halving or roll back. Preserve zero as a usable threshold for small positive gains.

Test the exact boundary at zero, negative realised gain with positive prediction below tolerance, a smaller positive batch after halving, and complete rollback. Cover negative CLI input and nonfinite library input. The existing dense test uses tolerance 1e-9 and threshold 1e-6, which cannot exercise this gap.
