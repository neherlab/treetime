# The host setup omits tools required by the fast checks

`docs/en/development/setup.md` ends the host procedure with `just check`. That command includes `lint-wasm-mt`, which rebuilds the standard library with `dev/cargo/wasm-mt.toml`. The host `setup` recipe installs the Dylint and Hawk toolchains, but omits the distinct nightly in `dev/docker/files/wasm-threads-toolchain` with `rust-src` and Clippy. The native Dockerfile installs it, Emscripten and WebAssembly archives. The host mise configuration supplies native archives.

## Resolution and verification

Separate native CLI prerequisites from the complete WebAssembly setup. Test each documented path on a fresh Linux host without any preinstalled nightly or container tool paths.
