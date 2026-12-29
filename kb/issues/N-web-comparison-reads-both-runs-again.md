# The comparison page reads both runs again

`compare_runs()` in `packages/app-wasm/src/results/compare.rs` builds the view of each run (`run_view()`) from its mounted output files, also when the page already holds both views in its query cache: the run list reads the view of each finished run for its headline, and the run page reads it to show the results. A comparison of two large `timetree` runs therefore parses both Auspice trees and summaries a second time in the query worker.

## Fix direction

Let the `ComparedRun` request (`packages/app-wasm/src/results/compare.rs`, caller `packages/app-web/src/queries/hooks.ts`) carry the cached run view, and read the outputs only of a run whose view the page does not hold. This changes the request contract in Rust and TypeScript and needs the run view types to deserialize.
