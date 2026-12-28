# Diagnostics lack the run context of progress events

`packages/treetime-utils/src/init/global.rs` formats diagnostic log records. Progress uses separate sinks in `packages/treetime/src/progress.rs`, and `packages/app-wasm/src/events.rs` sends structured events of one web run through a callback. The diagnostic formatter has no corresponding run identifier.

> [!IMPORTANT]
> **Decision required.** Keep the two paths, extend the sinks, use tracing for diagnostics only, or unify reporting? A shared subscriber must preserve per-run routing, iteration data, typed warnings and CLI filters. Its propagation across rayon workers remains open. See [kb/proposals/logging-and-progress-unified-reporting.md](../proposals/logging-and-progress-unified-reporting.md).
