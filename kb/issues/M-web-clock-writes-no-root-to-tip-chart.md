# The web app writes no root-to-tip chart

The `clock` command writes the root-to-tip chart (`--output-rtt-chart`, `.rtt.svg`, one of its default outputs) in the CLI, and never in the web app. The WebAssembly build of `app-commands` has no chart code: `fn write_clock_chart()` in [packages/app-commands/src/commands/clock/run.rs](../../packages/app-commands/src/commands/clock/run.rs) has a second version for `target_family = "wasm"` that reports the chart as an unavailable output ("the web app back end draws no charts"), and `plotters` and `treetime-charts` are dependencies only for other targets ([packages/app-commands/Cargo.toml](../../packages/app-commands/Cargo.toml), section `[target.'cfg(not(target_family = "wasm"))'.dependencies]`). The comment in that manifest gives the reason: plotters measures text through the browser page on WebAssembly targets, and a web worker has no page.

The config check of the web app keeps the chart out of the effective config: the defaults of a web run leave out every output of the chart format, and an explicit chart output is a problem of the config at `/output_selection` or at its file setting, "the web app draws no charts, so it cannot write the output of --output-rtt-chart", with the help to leave the output out because `treetime` on the command line draws it (`fn undrawn_output_diagnostics()` in [packages/app-wasm/src/command.rs](../../packages/app-wasm/src/command.rs)). For `clock`, `output_selection: [all]` names the chart and is rejected too.

## Impact

- A web `clock` run has no root-to-tip chart file, and a user who wants it runs the command line. The command line and YAML that the page shows leave the chart out, so the CLI writes the same files
- A `clock` config that selects `all` outputs or names the chart, for example one loaded from a CLI run, fails the config check in the web app until the user removes the chart
- The run page draws its own root-to-tip plot from the regression table (`packages/app-web/src/runs/RootToTipPlot.tsx`), so the user still sees the regression

## Fix direction

Draw the chart in the run worker without the text measurement of plotters, for example with `text_width()` of `treetime-charts` (`packages/treetime-charts/src/text.rs`), which measures text as the SVG renderer does but compiles today only for targets other than WebAssembly.

> [!IMPORTANT]
> **Investigation required.** Which parts of plotters and `treetime-charts` (fonts, SVG to PNG and PDF conversion) build for `wasm32-unknown-emscripten`, and whether the SVG chart of the module equals the chart of the CLI.

## Validation

- A web `clock` run with default outputs lists the chart file, the config check accepts an explicit chart output, and the chart bytes equal the chart of the CLI for the same config, or differ only as the decision on platform rounding allows ([M-timetree-outputs-depend-on-the-rounding-of-the-platform.md](M-timetree-outputs-depend-on-the-rounding-of-the-platform.md))
