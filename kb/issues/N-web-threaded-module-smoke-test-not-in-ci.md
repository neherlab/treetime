# The smoke test of the threaded WebAssembly module does not run in CI

The `Web app` workflow builds the web app for production on every push, with both modules in the dist profile, but no check runs the smoke test of the threaded module. The run worker of the web app uses the threaded module by default, so a change that breaks a threaded run can reach the hosted web app without a failing check.

## Evidence

- The `CI` workflow runs one job per check group on every pull request and on pushes to `rust`, each through `dev/docker/run just check-group <group>` (`.github/workflows/cli.yml`)
- The `clippy` group runs `lint-wasm` and `lint-wasm-mt`, and the `tests` group runs `test-wasm` (`checks_tests` in `justfile`). `test-wasm` builds the single-threaded module and runs the Bun smoke test `packages/app-wasm/smoke.ts`. `test-wasm-mt`, which runs the same smoke test under Node on the threaded module with 2 and with 8 threads, is outside every gate; its recipe comment gives the reason that it is slow
- The `Web app` workflow runs `just build-web` on every push to any branch and when a pull request opens or reopens, in the image of the WebAssembly target (`.github/workflows/web.yml`). It links the threaded module but never runs it
- The threaded module depends on version pairs that must change together: the nightly of the threaded build and its `-Zbuild-std`, Emscripten and the threaded OpenBLAS archive (`binarylandia/build_openblas`), which links only with the Emscripten version that built it, and the pthread pool of the module

## Fix direction

Run `test-wasm-mt` on every pull request: in the `tests` check group when its image holds the nightly toolchain, Emscripten, and the threaded archives, otherwise as a step of the `Web app` workflow, which already uses the image of the WebAssembly target.

## Validation

- A pull request that breaks a run of the threaded module fails a CI check
