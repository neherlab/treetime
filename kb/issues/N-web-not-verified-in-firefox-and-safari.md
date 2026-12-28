# The web app is not verified in Firefox and Safari

The WebAssembly module of the web app runs in Node and Bun in the smoke tests. The page, the start of the query, run, and ZIP workers, the inputs that the workers read through `WORKERFS`, the threaded module, and the downloads have not run in Firefox or Safari, and the memory of the workers has not been recorded in any browser.

## Evidence

- `just test-wasm` and `just test-wasm-mt` run the smoke test in Bun and Node; TypeScript tests of the project run without browsers by project rule
- The `Web app` workflow (`.github/workflows/web.yml`) publishes the web app as the hosted site, so people open it in every browser. The headers that make the page cross-origin isolated are set for the dev and preview servers (`packages/app-web/vite.config.ts`); no file of the repository sets them for the hosted site
- Chrome reads input Blobs through `WORKERFS` in both builds; the read times are in [kb/decisions/web-app-webassembly-workers.md](../decisions/web-app-webassembly-workers.md#input-reads). No tool of the agent setup drives Firefox, so the same probe did not run there
- Browser behavior that Node does not show: the content security policy of the page (`'wasm-unsafe-eval'`), cross-origin isolation and shared memory, `WORKERFS` reads of `File` and `Blob` objects, the memory limit per page (iOS Safari allows much less than 4 GiB, [emscripten#19144](https://github.com/emscripten-core/emscripten/issues/19144)), and the transfer of output Blobs between a worker and the page

> [!IMPORTANT]
> **Investigation required.** Run the web app in current Firefox and Safari: load an example dataset, run `ancestral` and `timetree` with and without `?jobs=1`, stop a run, download a file and the ZIP of all outputs, and record the memory of the query and run workers, also in Chrome. Check on the hosted site that the page is cross-origin isolated (`crossOriginIsolated` in the console), because a page without isolation runs every run on one thread.

## Validation

- The steps above pass in each browser that the web app supports, and the supported browsers are documented
