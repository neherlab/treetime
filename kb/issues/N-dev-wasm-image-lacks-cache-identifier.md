# The dedicated WebAssembly image uses native compiler store names

The `justfile` selects the `wasm-` prefix from `CROSS_COMPILE`. `dev/docker/run` reads this variable to choose `dev/docker/cross-wasm.dockerfile` but does not forward it. This Dockerfile does not set it. With the default checkout settings the prefix is empty inside the image. Local builds share store names with the native image. The CI archive keys separately include the image.

## Resolution and verification

Pass the resolved image kind to the recipes. Compare the build and lint store paths in both images and both WebAssembly modes. Confirm that incompatible builds cannot select the same store.
