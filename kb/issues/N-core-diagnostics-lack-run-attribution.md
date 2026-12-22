# Diagnostics lack the run context of progress events

`packages/treetime-utils/src/init/global.rs` formats diagnostic log records. Progress uses separate sinks in `packages/treetime/src/progress.rs`, and `packages/app-backend/src/job.rs` sends structured events through a callback for one job. The diagnostic formatter has no corresponding job identifier.

> [!IMPORTANT]
> **Decision required.** Keep the two paths, extend the sinks, use tracing for diagnostics only, or unify reporting? A shared subscriber must preserve per-job routing, iteration data, typed warnings and CLI filters. Its ownership in the desktop host and propagation across rayon workers remain open. See [kb/proposals/logging-and-progress-unified-reporting.md](../proposals/logging-and-progress-unified-reporting.md).
