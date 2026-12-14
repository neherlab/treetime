---
title: Setup
description: Build TreeTime in the build container or on the host, and the optional settings of a machine.
---

TreeTime builds in two ways: in the build container (recommended), or directly on the host. Both run the same `just` recipes with the same tool versions, which `.config/mise.toml` pins and `.config/mise.lock` locks by URL and checksum.

## Build container (recommended)

Requirements: Docker with buildx, git, and bash (the stock bash 3.2 of macOS works).

```bash
git clone https://github.com/neherlab/treetime
cd treetime
./dev/docker/run just setup
./dev/docker/run just check
```

`./dev/docker/run <command>` runs a command in the container, and without a command it opens a shell. The first run builds the image, which takes a while; later runs reuse it until one of its build inputs changes. The build prints nothing unless it fails, and a failed build prints its whole log; to watch a long build, set `BUILDKIT_PROGRESS=plain`. Notes:

- The checkout is mounted at its host path, and the git metadata is mounted read-only. Commit on the host
- Build output goes to `.build/container/`, and the caches of the container to `.cache/container/` of the main checkout (see [Caches](#caches))
- The images link OpenBLAS, liblzma, and libzstd as static prebuilt archives instead of compiling them in every new target directory: OpenBLAS of [binarylandia/build_openblas](https://github.com/binarylandia/build_openblas), built from one OpenBLAS develop commit with clang and flang of LLVM 23, with the Fortran runtime of flang (`libflang_rt.runtime.a`) that its LAPACK calls, and liblzma and libzstd of [binarylandia/staticbourg](https://github.com/binarylandia/staticbourg). `.config/mise.image.toml` pins one archive of each library per target, and `.config/mise.image.lock` locks them by URL and checksum. `dev/docker/files/install-image-libraries` installs the archives of the image's targets, the Windows targets included, and writes their pkg-config folders into the `[env]` table of `/.cargo/config.toml`, so the build scripts of `treetime-openblas`, `liblzma-sys`, and `zstd-sys` link the archives through pkg-config; the threaded WebAssembly build takes its own OpenBLAS, liblzma, and libzstd from `/.cargo/wasm-mt-env.toml`. The folders are named after the archive versions, so a new archive changes the environment of the build scripts, and cargo reruns them and relinks every binary, test, and addon
- The image build stops when the build record of an archive names another LLVM release, target toolchain, or Emscripten version than the image's entries, or other CPU flags than `export_dist_flags` of `dev/lib/dist-flags.sh`. `just prebuilt-libs-check` fails when the liblzma and libzstd archives have other C versions than `liblzma-sys` and `zstd-sys` of `Cargo.lock` bundle (a crate update then needs a new staticbourg release first), when the entries of one library name different releases, and when the CPU level of the development builds in `.cargo/config.toml` differs from that of `export_dist_flags`
- The native image compiles and links x86_64 code with clang of LLVM 23 on the sysroot, crt files, libgcc, and libstdc++ of the GCC 16.2.0 toolchain of the shipped Linux build, so the binaries built there need glibc 2.17 or later and also run on the host. Its `/.cargo/config.toml` adds mold as the linker of development builds
- Commands run as your user, with all Linux capabilities dropped
- Each container is named `treetime-<image>-<start time>-<process id>`, such as `treetime-native-20261022-011500-4242` or `treetime-aarch64-apple-darwin-20261022-011500-4250`, so `docker ps` shows what it runs. It uses at most `TREETIME_DOCKER_CPUS` CPUs (see [Machine settings](#machine-settings))
- On Apple Silicon and other arm64 hosts the image runs under x86_64 emulation, which is slower
- The container uses host networking, so the dev servers are reachable from the host browser. On Docker Desktop, turn on host networking in the settings. `TREETIME_DOCKER_NETWORK=none` runs a container without network, and `MISE_OFFLINE=1` keeps mise from asking the network, for example to prove that a build needs nothing beyond its caches: `TREETIME_DOCKER_NETWORK=none MISE_OFFLINE=1 ./dev/docker/run just build-dist`

## Host

Requirements: [mise](https://mise.jdx.dev), [rustup](https://rustup.rs), bash 4 or later (on macOS: `brew install bash`), and a C toolchain with pkg-config. On Debian and Ubuntu:

```bash
sudo apt-get install build-essential pkg-config
mise install
just setup
just check
```

Host builds go to `.build/host/`. Host builds of the Rust code are tested on Linux x86_64 only; on macOS, build in the container. The dylint and IQ-TREE tools are available on Linux only; run the recipes that need them in the container on other hosts.

With mise active, `mise install` also installs the static OpenBLAS and liblzma archives of the shipped Linux and macOS builds (the `openblas` and `liblzma` entries of `.config/mise.toml`), and `HOST_PKG_CONFIG_PATH` puts their pkg-config folders before your own `PKG_CONFIG_PATH`, so native builds link these archives statically, as the release does. libzstd compiles from the bundled C sources of `zstd-sys`.

Without the mise archives, a build links the OpenBLAS of the system, which the build script of `treetime-openblas` finds through pkg-config; when it finds none, the build stops with the install commands of each platform (`packages/treetime-openblas/build.rs`). On Debian and Ubuntu, install `libopenblas-dev`; pkg-config finds it without further settings. Such a build also needs `protoc` for the UShER schemas (`protobuf-compiler` on Debian and Ubuntu), which mise otherwise provides. A system OpenBLAS differs from the project builds:

- A multi-threaded OpenBLAS, such as the default `libopenblas-pthread-dev` of Debian and Ubuntu, starts its own threads next to the threads of TreeTime, which compete for the CPUs. `OPENBLAS_NUM_THREADS=1` avoids this
- Its results can differ in the last digits from those of the project builds

Remove any `[target.<target>.openblas]` table from `~/.cargo/config.toml` that an earlier host setup added: such an entry replaces the build script of `treetime-openblas` without a message.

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

The modules require `tt_phylo_runtime` (static libstdc++ and zlib) of the same release, and the OpenMP modules require `openmp` (the static libomp). With mise active, `mise install` installs these archives on Linux and macOS hosts, x86_64 and arm64 (the `phylo-*` entries of `.config/mise.toml`), and `HOST_PKG_CONFIG_PATH` puts their pkg-config folders on the search path. On another host, unpack the archives of your target from the release `phylo-1-2026-12-10_16-59-31` and add each `lib/pkgconfig` folder to `PKG_CONFIG_PATH`; `pkg-config --static --libs tt_iqtree_omp` then prints the link flags of a library with its runtimes.

A build that finds no archive of a library, or an archive of another release, still compiles: the build script prints one cargo warning that names the release, and the methods of that library are unavailable in that build. `treetime build --tree-builder <method>` then stops with a message that lists the available methods. The build container always has every archive that the release publishes for its targets (`dev/docker/files/install-image-libraries`), and `just prebuilt-libs-check` checks that the image entries, the host entries, and `RELEASE` name the same release.

Host builds link with rust-lld, the default linker of rustc. mold is optional: add `"-Clink-arg=-fuse-ld=mold"` to the `rustflags` of `[target.x86_64-unknown-linux-gnu]` in `~/.cargo/config.toml`. A relink of the CLI after a one-file edit takes about as long with mold as with rust-lld, because the compile of the changed crate dominates.

## Caches

The dev scripts keep project-owned caches in `.cache/` of the main checkout, shared by all its worktrees. Host builds keep your Cargo and Bun homes and configuration. Container builds use `.cache/container/`. Cargo sources and smoke snapshots check their contents and use `<side>/<tool>/`. Bun and optional kache stores use `<side>/<tool>/<version>-<digest>`, with the first eight digits of the pinned release checksum in `.config/mise.lock`. Deleting a cache costs only the time to fill it again.

- `cargo`: the container Cargo home with registry and git sources, preserved across Rust version changes
- `bun`: the container Bun package cache. An install holds a lock inside the mounted folder and uses `--backend=copyfile`, so a patched checkout cannot change shared packages. On file systems with reflinks (btrfs and XFS), copies use no extra package space; on ext4, each checkout holds a full package copy. Host installs keep Bun's default backend. Electron packaging uses checkout-local downloads without holding the shared install lock
- `smoke`: the snapshot store of `dev/smoke`

`dev/docker/run` mounts Cargo at `/cargo-home`, so compiled source paths do not depend on the optional hook. Smoke uses the mounted `SMOKE_STORE` value inside the container.

### Optional: compiler caching

Set `DEV_KACHE=1` to enable [kache](https://github.com/kunobi-ninja/kache). Every other value, including `DEV_KACHE=`, uses normal builds without a kache daemon, store, or audit step. Kache builds use `<target>/kache`; plain builds keep their original target folders. A custom `RUSTC_WRAPPER` stays active and disables kache with a message. Direct Cargo commands keep their own target settings.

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
