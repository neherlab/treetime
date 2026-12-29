# Evaluate the final branch-length and rate fit before an SPR search

In `packages/treetime/src/optimize/run_loop.rs`, `iterate` evaluates then fits. If it exhausts its budget, `spr_refinement` passes the unevaluated result to `settle`. That function restores the best **evaluated** state via `TopologyHistory::restart`. Thus every exhausted SPR fit discards its last update. With `--max-iter 1` no fitted lengths or rates survive into search, even between cycles. The later final phase already evaluates its last update.

On the [binary fixture](../reports/2026-12-29-spr-review.md#six-tip-reproduction), the first search starts at −561.870 with one iteration. With two iterations the score after one fit is −430.318. A search from poor starting lengths can rank the benefit of refitting a neighbourhood as a topology gain.

Use a common helper for both sequence-only fitting calls. When `iterate` exhausts the limit, evaluate once before settling, keeping the better state. Preserve the history reset across objectives. Do not repeat the evaluation on convergence or run another fit.

Test one iteration, a worse final update, early convergence, and the first refit after a move on a multi-rate input. Verify the actual pre-search score against a fresh pass at the selected lengths and rates. Keep the zero-iteration skip.
