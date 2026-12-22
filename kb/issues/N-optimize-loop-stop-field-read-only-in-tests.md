# Only tests read the stop reason in the optimization loop result

Only tests read `OptimizeLoopResult::stopped_at`, the iteration and reason for stopping. The field has a dead-code exemption in production [packages/treetime/src/optimize/run_loop.rs#L211-L212](../../packages/treetime/src/optimize/run_loop.rs#L211-L212). The loop already reports the stop through `log_stop()` [run_loop.rs#L217-L232](../../packages/treetime/src/optimize/run_loop.rs#L217-L232).

## Fix direction

Keep the stop reason local to the loop and let tests observe the log or check the stop rule directly.

## Proposed implementation plan

1. Remove `stopped_at` from `struct OptimizeLoopResult` in `packages/treetime/src/optimize/run_loop.rs`.
2. Rewrite the tests that read the field (`rg 'stopped_at' packages/treetime/src/optimize/__tests__`) to observe the log lines that `log_stop()` writes through a test `LogSink`, or test `fn stop_reason()` in `loop_history.rs` with a hand-made likelihood history (oracle: the stop rule applied by hand to the given sequence).
3. Validate with `just lint-rs` and `just test-rs`.
