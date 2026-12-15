---
title: TreeTime developer guide
description: Build the Rust CLI, run it on the example data, and check a change.
---

## Get the Rust source

Use the `rust` branch for TreeTime 1.x. A plain clone checks out `master`, the Python version.

```bash
git clone --branch rust https://github.com/neherlab/treetime.git
cd treetime
```

Already have a clone? Run `git branch --show-current`. If it says `master`, save any local changes and run `git switch rust`. You should see `justfile` and `dev/docker/run` at the root.

## Choose a build

| What you want to do                                 | Where to start                             |
| --------------------------------------------------- | ------------------------------------------ |
| Work with the same tools and libraries as CI        | [Docker](#build-with-docker) (recommended) |
| Work on the CLI with the project's native libraries | [mise](#build-with-mise)                   |
| Use your own Rust and system libraries              | [Cargo](#build-with-cargo)                 |

Choose one path. Run the commands from the root of the clone.

### Build with Docker

Use Git, Bash and Docker with Buildx. The container supplies Rust, mise and the task runner, `just`. On Docker Desktop, enable host networking. On Apple Silicon, Docker runs the x86_64 image under emulation.

```bash
./dev/docker/run just run treetime --version
```

This builds the CLI and prints its version. The first run downloads the build image or builds it locally. A local image build is quiet by default. To watch it, put `BUILDKIT_PROGRESS=plain` before the command.

Edit files on your machine. The container sees your edits and writes results back into the same checkout. Repeat the command to rebuild after a change. [Try the example](#run-an-example).

### Build with mise

On Linux x86_64, install [rustup](https://rustup.rs/) and [mise](https://mise.jdx.dev/getting-started.html). Activate mise in your shell so it can put `just` on your path. You also need Bash 4 or later, a C and C++ toolchain, Make and pkg-config. On Debian or Ubuntu:

```bash
sudo apt-get install build-essential pkg-config
```

Review `.config/mise.toml` before trusting the checkout. Install the task runner, `just`, then use it to set up the CLI:

```bash
mise trust
mise install just
just setup cli
just build
just run treetime --version
```

You should see the TreeTime version. The CLI setup installs the Protocol Buffers compiler and the pinned Binarylandia archives. It skips JavaScript packages and the extra Rust toolchains for linting.

You can now use Cargo directly. Keep mise active so Cargo can find the libraries through `HOST_PKG_CONFIG_PATH`. From the workspace root, use `cargo run --bin treetime -- --help` to select the CLI. Plain `cargo build`, `cargo clippy` and `cargo test` target the workspace. [Try the example](#run-an-example).

### Build with Cargo

This path uses [rustup](https://rustup.rs/) and system packages. You can skip Docker, mise and just. On Debian or Ubuntu with Linux x86_64:

```bash
sudo apt-get install build-essential pkg-config libopenblas-dev protobuf-compiler
cargo run --locked --bin treetime -- --version
```

Rustup reads `rust-toolchain.toml` and installs the selected toolchain. Cargo writes the executable to `target/debug/treetime` by default.

### Check which tree builders you have

Cargo checks for the exact library versions through pkg-config at compile time. If a `build_phylo` archive is missing or incompatible, compilation succeeds with a warning. The binary can still analyze an existing tree.

| Libraries found                | Available tree builders                                                                          |
| ------------------------------ | ------------------------------------------------------------------------------------------------ |
| System packages alone          | `native-parsimony` and `native-nj`                                                               |
| All six Binarylandia libraries | Both native methods plus `cmaple`, `iqtree`, `fasttree`, `raxml-ng`, `raxml8` and `veryfasttree` |

To check your binary, deliberately omit the method:

```bash
cargo run --locked --bin treetime -- build --alignment data/flu/h3n2/20/aln.fasta.xz
```

The command exits with an error that lists the methods compiled into this binary. If a method you need is missing, rebuild with [mise](#build-with-mise) or use [Docker](#build-with-docker).

## Run an example

Fit a molecular clock to the 20 influenza samples included in the repository. The tree supplies the branch lengths and the metadata supplies the sampling dates.

```bash
./dev/docker/run just run treetime clock \
  --tree data/flu/h3n2/20/tree.nwk \
  --metadata data/flu/h3n2/20/metadata.tsv \
  --output-clock-model tmp/clock.json
```

For a mise build, start the command with `just run treetime clock`. For a Cargo build, use `cargo run --locked --bin treetime -- clock`. Keep the same three options.

Open `tmp/clock.json`. Look for `clock_rate`, `intercept` and `stats`. To trace the command in the source, start at `packages/app-commands/src/commands/clock/run.rs`. The model lives in `packages/treetime/src/clock/`.

## Check a change

Use the container for the project checks. Run `setup` once to install JavaScript dependencies. Run `check` after your edits:

```bash
./dev/docker/run just setup
./dev/docker/run just check
```

This checks formatting, lints, types and fixtures. Run the tests or build for the part you changed:

| Change        | Command                            |
| ------------- | ---------------------------------- |
| Rust          | `./dev/docker/run just test-rs`    |
| TypeScript    | `./dev/docker/run just test-ts`    |
| Documentation | `./dev/docker/run just build-docs` |

Run `./dev/docker/run just` to list all tasks. If a check fails, read the named log in `tmp/checks/`. Commit changes on your machine, where Git can write to the repository.

For native development beyond the CLI, run `just setup` after installing mise and just. This installs the remaining tools, lint toolchains and JavaScript dependencies. Use Docker for WebAssembly checks: the image includes Emscripten, a separate Rust nightly and the WebAssembly libraries.

## Find the code

| Area                                   | Directory                                        |
| -------------------------------------- | ------------------------------------------------ |
| CLI entry point and argument parsing   | `packages/app-cli/`                              |
| Commands and output files              | `packages/app-commands/`, `packages/app-output/` |
| Algorithms and data structures         | `packages/treetime/`, `packages/treetime-*/`     |
| Shared interface and design components | `packages/app-ui/`, `packages/design/`           |
| Web and desktop apps                   | `packages/app-web2/`, `packages/app-desktop/`    |
| Documentation pages and site           | `docs/en/`, `packages/app-docs/`                 |
| Example inputs                         | `data/`                                          |
| Python reference implementation        | `packages/legacy/treetime/`                      |

See the [build environment](https://docs.treetime.neherlab.org/dev/en/development/setup) for library selection and cache settings, and [everyday commands](https://docs.treetime.neherlab.org/dev/en/development/commands) for more examples.
