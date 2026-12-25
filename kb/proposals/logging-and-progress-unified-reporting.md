# Unified logging and progress reporting across packages and clients

The workspace has two independent reporting paths. Diagnostics go through the `log` crate macros, rendered by `env_logger` with the formatter in `packages/treetime-utils/src/init/global.rs`. User-facing progress goes through two sink traits in `packages/treetime/src/progress.rs`, `StageSink` for stage reports and `LogSink` for log lines, passed as separate parameters and implemented by one adapter per client surface. An author writing a message has to decide which of the two to call, and a computation that reports progress has to accept a sink parameter. This proposal replaces both with one emit path built on `tracing`, where each client installs its own renderer.

## Current state

| Path                 | Emit                                   | Renderers                                                                                                                                                                                    |
| -------------------- | -------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Diagnostics          | `log::info!` and siblings              | `env_logger`, configured from the verbosity flags in `packages/app-cli/src/cli/verbosity.rs`                                                                                                 |
| User-facing progress | `report` on a `StageSink`, `log` on a `LogSink` | `BarProgress` and `TextProgress` in `packages/app-cli/src/cli/progress.rs`, `JobProgress` in `packages/app-backend/src/job.rs` for the server stream and the native module |

`StageSink` declares `report(stage, fraction, message)` and `iteration(record)`; `LogSink` declares `log(level, message)` and `log_enabled(level)` and `warning(warning)`. `NoopProgress` implements both for callers that report nothing.

## Motivation

- **Two paths for one concern**: the same function may need to tell the user what stage it reached and tell a developer why a value looks wrong. Those are different macros with different plumbing, and the choice is made per call site with no rule behind it
- **The sink travels through signatures**: every function on a path that reports progress carries a sink parameter, including functions that only pass it down. The parameter exists for transport, not for the computation
- **No attribution when output interleaves**: passes run in parallel through `rayon`. A diagnostic line without a run identifier does not say which run, dataset, or partition produced it
- **Timing needs its own code**: measuring how long a pass took requires a timer written by hand at each place of interest
- **Structured reports**: stage messages carry a name, fraction and text. Timetree iteration numbers and likelihoods already reach the app through `JobEvent::Iteration` (`packages/app-backend/src/job.rs`). Typed warnings reach the run record through `packages/app-backend/src/runs/warnings.rs`. A shared reporting path must preserve both

## Wiring

The proposed subscriber would replace `env_logger`. Keep the CLI verbosity levels. Record run and stage fields on spans for diagnostic filtering, stage timings and error context through `tracing-error`.

- **Audience marker**: the `progress` target marks events meant for the user, and events without it are diagnostics. A target was chosen over a field because a per-layer filter can select a target with a static check, while a field selector has to inspect the values of every event. The per-layer filters are what keep the progress display working under `--quiet`, so the cheaper selector is the one that supports them
- **Selection**: a renderer selects on the target, so one call site serves both audiences without the author choosing one
- **Bar ownership**: the command line bar belongs to a span, so each command opens one span that lives for the run and carries the bar
- **Dependency output**: `tracing-subscriber` captures records emitted through the `log` crate, so crates that use `log` reach the same output without change

## Disadvantages

### One filter governs two audiences

The CLI selects `NoopProgress` at level Off, a bar on a terminal unless disabled, and text otherwise (`packages/app-cli/src/run.rs`). The bar shows stages regardless of its log level. Text stages require Info. A global filter could suppress the bar with the diagnostics. Use separate filters for each audience.

### Routing moves from object identity to a field

Prevention: open the run span at the request boundary before any work starts, and drop events with no run identifier rather than broadcasting them.

Today `JobProgress` emits into one job. `run_events_sse` in `packages/app-server/src/events.rs` subscribes by job ID and sequence. Both WebAssembly and the native module use the app-server routes. A shared subscriber must route each event by run ID to the corresponding job and preserve replay order. An event without a run ID must never reach another client.

### Parallel workers start without the span

A rayon worker does not inherit the calling thread's span. Capture it at each parallel boundary:

```rust
let span = Span::current();
nodes.par_iter().for_each(|node| {
  let _enter = span.enter();
  debug!(node = %node.key(), "Refining branch length");
});
```

### Field names are fixed at the call site

Fields are declared by name where the event is written:

```rust
info!(target: "progress", stage = "marginal", iteration = 3, log_lh = -12043.18, "Marginal reconstruction");
```

A value that a view wants but that no call site declares cannot appear in the payload, and a field present only in some iterations has to be declared empty and filled in later:

```rust
let span = info_span!("marginal", iteration = field::Empty);
span.record("iteration", 3);
```

Prevention: treat the field set as part of the interface contract, listed next to the `ProgressEvent` schema, rather than as free-form data.

### An attribute without `skip` formats its arguments

```rust
#[instrument]
pub fn reconstruct(graph: &Graph, cancel: &dyn Cancel) -> Result<(), Report> {
```

Every call formats the whole graph through `Debug` to record it as a span field. The cost appears at runtime and nothing reports it as a mistake.

Prevention: `skip` every argument that is not a small scalar or a name, and state that rule where instrumentation is described.

### Hot paths must stay free of spans

A span per tree node or per alignment site could slow the pass. Instrumentation belongs at command, pass, and request level, and a timing comparison against the current code is the check that this held.

### Smaller items

- **Silence has three causes instead of one**: a missing subscriber, a filter, or layer ordering. Diagnosing takes longer than with `env_logger`

## Alternatives

- **Convert diagnostics only**: replace `log` with `tracing` and keep `StageSink` and `LogSink` for user-facing progress. Smaller change, and routing stays with the response object, but the two paths and the sink parameter remain
- **Extend `StageSink` and `LogSink` with structured fields and a run identifier**: keeps the current transport and adds attribution to it. This reimplements span propagation, field recording, and filtering inside the project
- **Keep both paths unchanged**: no work, and the attribution problem stays. Acceptable only if the server never runs analyses concurrently

## Migration path

1. **Add the dependencies**: `tracing`, `tracing-subscriber`, and `tracing-error`, and initialize the subscriber where `env_logger` is initialized today
2. **Convert the diagnostic call sites**: turning values formatted into the message into fields
3. **Add the spans**: at command entry points and pass boundaries, carrying the run identifier, the dataset, and the stage
4. **Cover the parallel boundaries**: enter the captured span inside every `rayon` worker closure
5. **Convert the progress call sites**: `StageSink::report` and `LogSink::log` become events on the `progress` target
6. **Replace the sinks with layers**: one layer per client, then remove the trait, the macros, and the sink parameters
7. **Remove the old dependencies**: `log` and `env_logger` leave the workspace

Steps 3 and 4 belong together. A span added without covering the parallel boundaries below it reports attribution that is missing from exactly the output that needs it.

## Verification

- **Routing**: two concurrent server runs produce two event streams, each carrying only its own run
- **Client output**: the command line bar and the run event stream match the current output, byte for byte where they are serialized
- **Verbosity**: the flags select the same levels as before for each command
- **Cost**: a representative pass shows no measurable slowdown, confirming that no span sits in a hot loop

## Open questions

- **Subscriber ownership on the bridge**: whether the native module may install a process-wide subscriber, given that the host process belongs to the desktop application. If the answer is yes, the module installs it once from its initializer so that repeated calls do nothing

## Evidence still to gather

> [!IMPORTANT]
> **Investigation required.** A spike wiring one command end to end would settle the routing and filter design before the migration starts. It covers one command, one span at the entry point, the bar layer, the stream layer, and two concurrent runs against the server. It answers whether routing by span field delivers each run to the right client, whether entering the span in `rayon` workers restores the fields, whether per-layer filters keep the bar under `--quiet`, and what a span closing costs on a representative pass. The spike is throwaway code and commits nothing.

[kb/issues/N-core-diagnostics-lack-run-attribution.md](../issues/N-core-diagnostics-lack-run-attribution.md)
