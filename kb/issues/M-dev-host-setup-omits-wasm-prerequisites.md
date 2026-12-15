# The host setup omits tools required by the fast checks

On a fresh host, `just setup` does not supply everything that `just check` needs. The latter includes `lint-wasm-mt`, which rebuilds the standard library with `dev/cargo/wasm-mt.toml`. The host `setup` recipe installs the Dylint and Hawk toolchains, but omits the distinct nightly in `dev/docker/files/wasm-threads-toolchain` with `rust-src` and Clippy. The native Dockerfile installs it, Emscripten and WebAssembly archives. The host mise configuration supplies native archives.

## Resolution and verification

Supply these WebAssembly prerequisites in the full setup. Keep `just setup cli` independent of them. Test `just check` on a fresh Linux host without any preinstalled nightly or container tool paths.
