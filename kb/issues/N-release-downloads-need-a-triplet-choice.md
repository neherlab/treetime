# Downloads need a choice among target triplets

## Summary

A user who downloads the CLI picks one of eight target triplets (for example `x86_64-unknown-linux-gnu` or `-musl`, `aarch64-pc-windows-gnullvm`). On Linux, the user also chooses between a glibc and a static musl binary. The musl binaries run on every Linux distribution; the release notes recommend the glibc binaries as the faster ones.

## Evidence

- `dev/cross/targets` lists the eight CLI targets; `dev/publish-nightly` uploads one asset per target. The table of its release notes (`CLI_ROWS`) groups the assets by operating system and CPU, with glibc and musl side by side in the Linux rows.
- The gnu CLI assets have users: the Nextstrain runtimes download `releases/latest/download/treetime-<x86_64|aarch64>-unknown-linux-gnu`, and the Debian image of `dev/docker/prod-images` copies the gnu binaries of the build. A release becomes the latest one only when it holds every target of `dev/cross/targets` (`release_is_complete()` in `dev/publish-nightly`).
- The compat jobs run the musl binaries on every distribution image of `dev/test-linux-distros-musl`, the empty `scratch` image included.

> [!IMPORTANT]
> **Decision required.** Which Linux CLI downloads a release offers:
>
> - Keep glibc and musl: the faster glibc binary stays available, and the user or the install script chooses
> - musl only: one file per architecture that runs everywhere, slower by an unmeasured amount. The Nextstrain runtimes must first change to the musl asset, and `release_is_complete()` must stop requiring the gnu assets

> [!IMPORTANT]
> **Investigation required.** The speed difference between the glibc and the musl binary has no recorded measurement. Time both on the same machine and dataset.

## Potential solutions

- An install script (`install.sh`, `install.ps1`) that picks the right asset for the machine. It does not depend on the decision.

## Proposed implementation plan

1. **Linux assets.** Only for the option "musl only": change the Nextstrain runtimes to the musl asset, then upload the CLI only for the musl Linux targets in `dev/publish-nightly`, and adapt `CLI_ROWS` and `release_is_complete()`. Keep building the gnu targets for the Debian image and the `app-napi` addon of the desktop app
2. **Install scripts.** Add `install.sh` (Linux, macOS: map `uname -s` and `uname -m` to the Linux or darwin triplet, with musl on a Linux system without glibc 2.17) and `install.ps1` (Windows: map `$env:PROCESSOR_ARCHITECTURE` to the gnullvm triplet), upload them as release assets, download the matching asset, check its checksum, and install into a user directory
3. **Tests.** Factor the platform-to-triplet mapping of `install.sh` into a function and test it with `bats` or a shell test recipe over the table of `uname` outputs (oracle: `dev/cross/targets`); run `install.sh` in the musl distribution images of `dev/test-linux-distros-musl` against a nightly release
4. **Validate.** `just lint-shell`, `just fmt-other`, `just lint-workflows` if a workflow changes
