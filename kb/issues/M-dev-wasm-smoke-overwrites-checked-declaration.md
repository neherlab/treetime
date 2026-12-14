# The WebAssembly smoke build overwrites the declaration under test

`just test-wasm` depends on `build-wasm`, which copies the single-threaded declaration over the tracked `packages/app-wasm/pkg/app_wasm.d.ts`. Local `just check-all` runs it in parallel with `generated-check`. If the copy finishes first, `dev/generated` compares the new declaration with another new copy. A stale checkout can pass. Separate CI jobs do not share this checkout.

## Resolution and verification

Keep generated declarations in build output during ordinary builds. Compare the two modules there and let only `just gen wasm-types` update the tracked copy. Check with a stale declaration: both smoke builds must leave it intact and the freshness check must fail.
