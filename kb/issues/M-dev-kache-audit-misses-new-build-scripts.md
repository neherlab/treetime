# The audit freshness check misses new implicit build scripts

`inputs_sha256` in `dev/kache-input-audit` reads the list of build sources from the previous record and separately discovers Cargo manifests and configuration. Adding `build.rs` to an existing crate that uses Cargo's default build script discovery need not change a manifest, lockfile or listed path. The new code can run during compilation without a new review.

## Resolution and verification

Include the current set of implicit build scripts in the freshness check. Test adding and removing a script with the manifest unchanged. An ordinary application source edit should keep the audit valid.
