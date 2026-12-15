---
title: Build environment
description: Where the build finds tools and native libraries, where it writes files and how to configure caches.
---

For your first build, follow the [developer guide](/development). Use this page to check which tools and libraries a build uses.

| Command                               | Tools                        | Default output directory        |
| ------------------------------------- | ---------------------------- | ------------------------------- |
| `./dev/docker/run just build`         | Development image            | `.build/container/cargo/debug/` |
| `just build`                          | Host Rust toolchain and mise | `.build/host/cargo/debug/`      |
| `cargo build --locked --bin treetime` | Current shell                | `target/debug/`                 |

## Build container (recommended)

`./dev/docker/run` opens a shell in the image. Add a command to run it in a fresh container. Each container runs as your user with Linux capabilities dropped. Git metadata is read-only. The container can write to the checkout, including `.build/container/`. It shares the [container caches](#caches) with other worktrees.

- **Image selection**: The wrapper computes the image tag from the build inputs. It reuses a local image, tries to pull a missing image, then builds it if the pull fails. Set `BUILDKIT_PROGRESS=plain` to see the build log as it runs
- **Resources**: `docker ps` shows containers named `treetime-<image>-<start time>-<process id>`. Set `TREETIME_DOCKER_CPUS` to limit CPU use (see [Machine settings](#machine-settings))
- **Network**: Development servers use host networking. Enable it in Docker Desktop. To check an offline build after filling the caches, run `TREETIME_DOCKER_NETWORK=none MISE_OFFLINE=1 ./dev/docker/run just build`

### Compilers and archives

The native image uses Clang from LLVM 23 with the GCC 16.2.0 sysroot, startup files, libgcc and libstdc++ for x86_64. The binaries require glibc 2.17 or later. The image selects mold in `/.cargo/config.toml` for development builds.

The image locks its toolchains and libraries in `.config/mise.image.toml` and `.config/mise.image.lock`. It links static archives of [OpenBLAS](https://github.com/binarylandia/build_openblas) with the Flang runtime, and [liblzma and libzstd](https://github.com/binarylandia/staticbourg). The host and image share the tool pins in `.config/mise.toml` and `.config/mise.lock`. To check the image's mise version, read `dev/docker/files/mise-version`.

`dev/docker/files/install-image-libraries` checks the compiler, target and CPU flags recorded in each archive against the image and `dev/lib/dist-flags.sh`. It writes target-specific pkg-config paths to `/.cargo/config.toml` and the threaded WebAssembly paths to `/.cargo/wasm-mt-env.toml`. A version change changes these paths so Cargo runs the affected build scripts again.

Run `just prebuilt-libs-check` to compare the compression library versions with `Cargo.lock`, the archive releases across targets and the CPU flags with `.cargo/config.toml`.

## Host

Use Docker on macOS for the same environment as CI. The native build instructions cover Linux x86_64.

### Which libraries did Cargo find?

`just setup cli` installs the pinned OpenBLAS and liblzma archives. With mise active, `HOST_PKG_CONFIG_PATH` puts their pkg-config directories before the ones in `PKG_CONFIG_PATH`. The native build compiles libzstd from the sources in `zstd-sys`. Rust uses rust-lld by default. To select mold on Linux x86_64, add `"-Clink-arg=-fuse-ld=mold"` to the rustflags for `[target.x86_64-unknown-linux-gnu]` in `~/.cargo/config.toml`.

Without the mise archives, Cargo looks for the system OpenBLAS. A threaded OpenBLAS can compete with TreeTime for CPU time. Set `OPENBLAS_NUM_THREADS=1` to limit it to one thread. A different OpenBLAS build can change the last digits of a result.

| Symptom                           | What to check                                                                                                                                   |
| --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------- |
| Cargo cannot find OpenBLAS        | Run `pkg-config --modversion openblas` in the shell you use for a system build. On Debian or Ubuntu, install `libopenblas-dev` and `pkg-config` |
| Cargo uses an unexpected OpenBLAS | Check `~/.cargo/config.toml` for a `[target.<target>.openblas]` table. It overrides the library's build script                                  |
| Cargo cannot find `protoc`        | Run `protoc --version`. Install `protobuf-compiler` on Debian or Ubuntu, or run `just setup cli` with mise                                      |

### Tree-building libraries

The tree-building methods `cmaple`, `iqtree`, `fasttree`, `raxml-ng`, `raxml8`, and `veryfasttree` call the static archives of [binarylandia/build_phylo](https://github.com/binarylandia/build_phylo), which `treetime-phylo-sys` links through pkg-config. Its build script (`packages/treetime-phylo-sys/build.rs`) accepts only the release that its `RELEASE` constant names, `1-2026-12-10_16-59-31`, and looks for these pkg-config modules:

| Library      | Module, first choice  | Module, fallback  | Threads        |
| ------------ | --------------------- | ----------------- | -------------- |
| CMAPLE       | `tt_cmaple_omp`       | `tt_cmaple`       | OpenMP, or 1   |
| IQ-TREE      | `tt_iqtree_omp`       | `tt_iqtree`       | OpenMP, or 1   |
| FastTree     | `tt_fasttree_omp`     | `tt_fasttree`     | OpenMP, or 1   |
| RAxML-NG     | `tt_raxmlng_pthreads` | `tt_raxmlng`      | pthreads, or 1 |
| RAxML 8      | `tt_raxml8_pthreads`  | `tt_raxml8`       | pthreads, or 1 |
| VeryFastTree | `tt_veryfasttree_omp` | `tt_veryfasttree` | OpenMP, or 1   |

The modules require `tt_phylo_runtime` (static libstdc++ and zlib) of the same release, and the OpenMP modules require `openmp` (the static libomp). With mise active, `just setup cli` installs these archives on Linux and macOS hosts, x86_64 and arm64 (the `phylo-*` entries of `.config/mise.toml`), and `HOST_PKG_CONFIG_PATH` puts their pkg-config folders on the search path. On another host, unpack the archives of your target from the release `phylo-1-2026-12-10_16-59-31` and add each `lib/pkgconfig` folder to `PKG_CONFIG_PATH`; `pkg-config --static --libs tt_iqtree_omp` then prints the link flags of a library with its runtimes.

A build that finds no archive of a library, or an archive of another release, still compiles: the build script prints one cargo warning that names the release, and the methods of that library are unavailable in that build. `treetime build --tree-builder <method>` then stops with a message that lists the available methods. The build container always has every archive that the release publishes for its targets (`dev/docker/files/install-image-libraries`), and `just prebuilt-libs-check` checks that the image entries, the host entries, and `RELEASE` name the same release.

Host builds link with rust-lld, the default linker of rustc. mold is optional: add `"-Clink-arg=-fuse-ld=mold"` to the `rustflags` of `[target.x86_64-unknown-linux-gnu]` in `~/.cargo/config.toml`. A relink of the CLI after a one-file edit takes about as long with mold as with rust-lld, because the compile of the changed crate dominates.

## Caches

The dev scripts keep project-owned caches in `.cache/` of the main checkout, shared by all its worktrees. Host builds keep your Cargo and Bun homes and configuration. Container builds use `.cache/container/`. Cargo sources and smoke snapshots check their contents and use `<side>/<tool>/`. Bun and optional kache stores use `<side>/<tool>/<version>-<digest>`, with the first eight digits of the pinned release checksum in `.config/mise.lock`. Deleting a cache costs only the time to fill it again.

- `cargo`: the container Cargo home with registry and git sources, preserved across Rust version changes
- `bun`: the container Bun package cache. An install holds a lock inside the mounted folder and uses `--backend=copyfile`, so a patched checkout cannot change shared packages. On file systems with reflinks (btrfs and XFS), copies use no extra package space; on ext4, each checkout holds a full package copy. Host installs keep Bun's default backend. Electron packaging uses checkout-local downloads without holding the shared install lock
- `smoke`: the snapshot store of `dev/smoke`

`dev/docker/run` mounts Cargo at `/cargo-home`, so compiled source paths do not depend on the optional hook. Smoke uses the mounted `SMOKE_STORE` value inside the container.

### Optional: compiler caching

Set `DEV_KACHE=1` to enable [kache](https://github.com/kunobi-ninja/kache). If you use the CLI setup on the host, run `just setup cli` with this setting to install kache. Every other value, including `DEV_KACHE=`, uses normal builds without a kache daemon, store, or audit step. Kache builds use `<target>/kache`; plain builds keep their original target folders. A custom `RUSTC_WRAPPER` stays active and disables kache with a message. Direct Cargo commands keep their own target settings.

Kache can return stale output for undeclared build-script or proc-macro inputs. `dev/kache-input-audit.toml` records the code that runs during the build and reads such inputs, with a review of each finding. It also records fingerprints of `Cargo.lock`, the Cargo manifests, `rust-toolchain.toml`, the tool pins in `.config/mise.*`, the Cargo and kache configuration, the auditor, and the build scripts and proc macros of the workspace. When a fingerprint differs or a finding has no review, builds run without kache after one warning, and `just check` fails (`just kache-input-audit-check`). A change of these files, such as a new dependency, therefore carries the refreshed record: run `just kache-input-audit` (it needs the network to fetch crates), write a review into the record for each new finding that it prints, and commit the record with the change. `just deps-update` and `just deps-upgrade` run the audit themselves. Dylint, hawk, and coverage compile without kache.

The checkout and all its worktrees share one kache folder, so a new worktree reuses the dependencies that another checkout compiled, also after a dependency update: kache keys each compile by its sources, arguments, and the artifacts of its dependencies. The key also holds a digest of the tool pins and the Cargo and kache configuration (`KACHE_KEY_SALT`), so a tool update gives every compile a new key. The folder holds one store per pass and toolchain (`build-<toolchain>`, `clippy-<toolchain>`, `cross-<target>`, and the `wasm-` stores of the WebAssembly image). Each store keeps its entries up to `cache.local_max_size` of `.config/kache.toml`. Above it, kache evicts entries down to 90 % of the limit, first those that were idle longest, were hit least, and free the most space.

`KACHE_STORE` overrides the kache root, also with the hook set. `KACHE_MAX_SIZE` is rejected with a message that names `cache.local_max_size`. `SMOKE_STORE` selects an absolute snapshot store independently of the hook. A `KACHE_STORE` or `SMOKE_STORE` that is no absolute folder or cannot be created leaves its folder out after a warning: kache is off, and every command that needs no snapshot store still runs.

### Old cache folders

The earlier `.cache/cargo/`, `.cache/bun/`, `.cache/kache/`, versioned `.cache/container/cargo/*/` and `.cache/container/smoke/*/`, `<target>/no-kache/`, and `~/.cache/treetime-smoke/` folders are safe to delete when no earlier checkout uses them. So are the stores of earlier audit records, the folders with a name of 64 hexadecimal digits in a kache folder (`<side>/kache/<version>-<digest>/<64 hex digits>/`), the kache folders of other kache versions, and the stores of other toolchains. An explicitly configured old kache store can also be deleted after its users stop. Keep the current `.cache/container/cargo/` folder itself.

### Optional: cache location

Set `CACHE_ROOT_COMMAND`, in the environment or `.env`, to a program that prints a cache folder for a checkout path; the dev scripts then keep their caches there. Without it, the caches stay in `.cache/` of the main checkout, shared by all worktrees. The scripts run `"$CACHE_ROOT_COMMAND" <checkout path>`:

- Exit 0 with one absolute folder on stdout: the caches go under that folder, with the layout above
- Exit 0 with no output: the default root
- Any other result (a missing program, another exit status, a relative path, more than one line): the scripts stop with an error that names the variable and the program

## Machine settings

Optional settings go into the gitignored `.env` in the checkout; `.env.example` lists them. `just` and the dev scripts read the file the same way: a variable of the environment wins over the file, and a value can name other variables as `${NAME}`, such as `KACHE_STORE=${HOME}/.cache/treetime-kache`, so one `.env` works for every user and machine. Write `${NAME}` rather than `$NAME`: `just` ends a bare name at the first character that is no letter or digit, so `$DEV_CACHE_HOME` reads as `$DEV`. A line that `just` cannot read stops the scripts with an error that names the line.

- `KACHE_STORE`: absolute folder of the kache stores in place of the cache root (see [Caches](#caches))
- `CACHE_ROOT_COMMAND`: program that names the cache root (see [Optional: cache location](#optional-cache-location))
- `DEV_KACHE`: only `1` enables audited kache builds (see [Caches](#caches))
- `SMOKE_STORE`: absolute snapshot store override
- `TREETIME_DOCKER_CPUS`: CPU budget of the containers that the dev scripts start, 8 when unset and at most the CPUs of the Docker daemon. A container of `dev/docker/run` uses at most this many CPUs; `dev/cross/all` and the Linux distribution tests divide the budget between the containers they run at the same time. Cargo in a container runs one job per whole CPU of its budget unless `CARGO_BUILD_JOBS` is set, so the compiler work stays within the budget also where a host daemon such as ananicy moves compilers out of the container cgroup
- `SMOKE_MIN_FREE_GIB`: free disk space that `dev/smoke` keeps on the file systems of the checkout and the snapshot store, 20 GiB when unset (see [Disk limits](/development/testing#disk-limits))
