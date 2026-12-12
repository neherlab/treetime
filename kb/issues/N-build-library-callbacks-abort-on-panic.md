# A panic inside a library callback aborts the process

The tree-building libraries call `fn log_line()`, `fn report_progress()` and `fn is_cancelled()` through an `extern "C"` boundary in `packages/treetime-phylo-sys/src/call.rs`. A panic that reaches this boundary aborts the process.

- **Native CLI and desktop**: the bridge sends events and reads the cancellation state. The caller runs the log and progress sinks and checks cancellation in `fn wait()` in `packages/treetime-phylo-sys/src/worker.rs`. A panic in a user sink occurs outside the C++ call
- **Web**: the bridge calls the sinks directly in `packages/treetime-phylo-sys/src/direct.rs`. The target uses `-Cpanic=abort` in `.cargo/config.toml`, so `catch_unwind` cannot recover a panic

> [!IMPORTANT]
> **Investigation required.** Identify a reachable panic in the native bridge itself before adding recovery code. Check conversion of a log line, event delivery when the caller disconnects and access to the cancellation state. A panic in a user sink does not reproduce this failure on native builds.
