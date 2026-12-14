# The dependency policy target list omits the deployed WebAssembly target

`.config/deny.toml` restricts the graph to the eight CLI targets and describes WebAssembly as outside the shipped graph. `.github/workflows/web.yml` ships `app-web2` with modules built for `wasm32-unknown-emscripten`. The policy does not explicitly cover dependencies selected only for that target.

## Resolution and verification

Check the union of the release targets of all products. Compare the dependency graphs before and after adding the WebAssembly target and review any additional findings.
