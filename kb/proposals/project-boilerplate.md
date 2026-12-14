# Shared project boilerplate for Rust tools and web applications

**Proposal.** Use TreeTime as the starting point for a common set of commands, tools and checks. A contributor should be able to build one CLI without the web toolchain, run checks for one part of the project and reproduce the pull request checks locally.

Each task has one implementation. The host, Docker and CI use the same recipes. For the same source, target, profile and libraries, the choice of machine or cache must preserve the result.

The commands below describe the proposed setup. For available TreeTime commands, run `just` or see the [justfile](../../justfile). See [project migrations](#project-migrations) for the changes and checks in each repository.

## Start with the task

| Task                         | Standard command        | Result                                                                            |
| ---------------------------- | ----------------------- | --------------------------------------------------------------------------------- |
| Find commands                | `just`                  | Grouped help for the products in this checkout                                    |
| Build the primary CLI        | `just build`            | A development binary. No web packages, compiler cache or release account required |
| Run it                       | `just run -- --version` | The version of the binary built from this checkout                                |
| Rebuild for a long local run | `just build release`    | An incremental optimized binary in `.out/`                                        |
| Iterate on Rust              | `just lint-rs`          | Native workspace Clippy                                                           |
| Run all TypeScript checks    | `just check-all-ts`     | Formatting, linting, types, unit tests and unused code                            |
| Prepare a distributable      | `just build dist`       | The primary CLI with the same optimization and CPU policy as CI                   |

- **Occasional CLI change**: Install Git, Bash, mise, rustup, a C toolchain and the project's native prerequisites. With mise active, run `mise install just`, `just setup cli`, then `just build`. Keep CLI tools in the base mise configuration and load extra tools only for their tasks
  - (+) No image download or frontend setup
  - (-) The host must supply compatible system libraries. TreeTime needs pkg-config, OpenBLAS and `protoc`. Report missing optional tree builders by name
- **Daily maintenance**: With Git, Bash and Docker, run `./dev/docker/run just setup` once. Use `./dev/docker/run just lint-ts` while editing and `./dev/docker/run just check-all-ts` for all TypeScript checks. On a prepared host, omit the wrapper
  - (+) Docker with Buildx supplies the same compiler, native archives and tools as CI
  - (-) Pulling or building images costs time and disk space. Cross-compilation still needs Docker
- **Parallel work**: Use one worktree per change. Transfer the exact revision and local edits to the build machine. Share a CPU and memory budget across jobs. Use `DEV_KACHE=1` independently of Docker. Record the revision and local diff
  - (+) Worktrees of one clone reuse downloads and compatible compilations
  - (-) Each machine needs its own cache and disk budget

## Create a repository

- **Commands**: Use one root `justfile`. Only leaf recipes run commands. All other recipes list dependencies. Use these dependencies to select the work on the host, in Docker and in CI. A second task list can silently omit a check
- **Configuration**: Declare the primary CLI, products, supported hosts, targets and ports in the local part of the `justfile`. Include only the corresponding shared recipes. An undeclared task or a missing tool must fail, never report success without work
- **Layout**: Use `packages/` for code, `dev/` for tools, `.config/` for settings, `.github/` for workflows, `docs/` for guides and `data/` for examples. Ignore build trees (`.build/`), deliverables (`.out/`), caches (`.cache/`) and logs (`tmp/`)
- **Environment**: Exported variables override the ignored `.env`, then project defaults. Document them in `.env.example`. Share parsing rules and forward only named variables. Use `jq` for JSON and `yq` for YAML and TOML in Bash
- **Services**: Reserve free ports atomically per worktree and reclaim stale reservations. `just status` reports addresses and revisions. `just health` probes each selected service. Keep HTTPS and remote execution optional
- **README**: Name the branch, supported hosts and prerequisites for each product. Test the public clone command. TreeTime v1 needs `git clone --branch rust https://github.com/neherlab/treetime.git` because the default branch contains v0

## Install and update dependencies

| Responsibility              | Owner                            | Required behavior                                                                                                                                         |
| --------------------------- | -------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Rust compiler               | rustup and `rust-toolchain.toml` | Pin the development compiler, components and targets. Isolate required nightlies from stable Rust                                                         |
| Other executables           | mise                             | Share `.config/mise.toml` and `.config/mise.lock` between host, Docker and CI. Lock image-only archives separately. Record URLs and checksums by platform |
| Rust libraries              | Cargo workspace                  | Inherit exact versions and lints. Commit `Cargo.lock` for each workspace. Build with `--locked`                                                           |
| JavaScript packages         | Bun workspace                    | Pin shared versions in the root catalog. Commit `bun.lock` and patches. Install with `--frozen-lockfile`                                                  |
| Python packages and scripts | uv                               | Lock project and script environments. Use Ruff for formatting and lint, pytest for tests. Test the installed wheel on supported Python versions           |
| Native scientific reference | Pixi                             | Only for a reference that must lock non-Python libraries with Python. TreeTime pins OpenBLAS and its thread count for v0 comparisons                      |

- **Version owners**: Share one tested set of tool versions. Derive duplicate values or check them for equality. Compare Bun with `packageManager`, its TypeScript compiler with the editor version and wasm-bindgen with the Rust crate. Keep package support ranges separate from development pins
- **Updates**: `just deps-update` refreshes locks within constraints. `just deps-upgrade` changes named constraints. `just tools-lock` relocks changed tools across platforms. Refresh the input audit, regenerate affected outputs and check them before committing locks and patches
- **Provenance**: Apply a seven-day minimum age to new third-party releases. Pin actions by commit and images by digest. Record exemptions, including urgent fixes. Run `just audit` on dependency changes and on a schedule for advisories and age checks

## Build the products

### Rust

- **Separate the library from its callers**: Use a Cargo workspace. Share parsing, validation, computation, commands and output formats. Keep CLI, HTTP, browser and desktop adapters small. One crate owns each native library link
- **Profiles**: `just build [mode]` and `just run [mode] -- [args...]` default to `dev`. Use `dev-opt` for long development runs, `release` for optimized rebuilds and `dist` for shipping. The separator keeps program arguments distinct from build modes
- **Measurement**: Base `just bench` and `just build profiling` on `dist`. Keep profiling symbols, isolate allocator instrumentation and pass the actual executable path to `just profile`. Record inputs, flags, libraries and thread count
- **Native inputs**: Match Rust and C CPU baselines. Check archive versions, runtime libraries and required features per target. Fail distribution builds with missing features. Test settings that differ between profiles, such as TreeTime's overflow checks in `release` but not `dist`

### Web, WebAssembly and desktop

- **UI**: Use React 19, Vite and strict TypeScript. Register apps, workers, tooling and generated bindings in `tsconfig.json`. Share React Aria controls, Tailwind tokens, icons and Paraglide translations. Bundle runtime assets locally
- **Web**: `just up-web <backend>` starts Vite. `just build-web <backend>` makes the static site. Use `http` or `wasm`. Omit the argument only for a single backend. Run expensive browser computation in workers
- **WebAssembly**: `just build-wasm` uses Cargo and matching wasm-bindgen in every profile. Use `wasm32-unknown-unknown` and apply wasm-opt at distribution time for Rust-only modules. For native archives that require Emscripten, let its linker invoke wasm-bindgen
- **Threads**: Isolate the atomics-enabled standard library and native archives. Compare exports and test page isolation and single-thread fallback. `just test-wasm` runs the single-threaded smoke test in Bun. `just test-wasm-mt` runs threaded jobs in Node with a deadline
- **Desktop**: `just build-desktop` builds the Electron UI and Node-API addon. `just package-desktop` assembles the target package. Validate process messages and test native loading and offline startup from the installed package

### Generate contracts and docs

- **One producer**: Derive schemas and CLI help from Rust. Generate TypeScript bindings, Python models and runtime validators from those contracts. For HTTP, use OpenAPI, a generated fetch client and Zod. Test what each consumer imports, including the installed Python package
- **One writer**: `just gen` updates tracked files in dependency order. `just generated-check` runs the same generators in a temporary tree and compares all outputs. Builds and tests must never rewrite the files being verified
- **Docs**: Use Markdown for guides and Astro for a published site so the docs can reuse UI components and generated settings. `just docs` previews edits. `just build-docs` verifies generated help, links, search, version routing, translations and content security policy. Preserve public paths and anchors during conversion

## Choose checks by use case

Use `just <action>[-<tier>][-<scope>]`. Omit the tier for routine work. `deep` runs only the additional checks. `all` combines both tiers. Omit the scope for the whole repository.

| Scope                    | Routine            | Deep only               | Both                    |
| ------------------------ | ------------------ | ----------------------- | ----------------------- |
| TypeScript               | `just check-ts`    | `just check-deep-ts`    | **`just check-all-ts`** |
| Rust                     | `just check-rs`    | `just check-deep-rs`    | `just check-all-rs`     |
| WebAssembly              | `just check-wasm`  | `just check-deep-wasm`  | `just check-all-wasm`   |
| Other files and metadata | `just check-other` | `just check-deep-other` | `just check-all-other`  |
| Repository               | `just check`       | `just check-deep`       | `just check-all`        |

### All TypeScript checks

Run **`just check-all-ts`** to check TypeScript without building Rust or WebAssembly. Each arrow means "includes". Rectangles group tasks. Rounded boxes show what each leaf checks. The diagram omits setup.

```mermaid
flowchart TD
    all["check-all-ts"] --> fast["check-ts"]
    all --> deep["check-deep-ts"]
    fast --> fmt["fmt-check-ts"]
    fast --> lint["lint-ts"]
    fast --> test["test-ts"]
    deep --> ld["lint-deep-ts"]
    fmt --> formatTool(["Formatting"])
    lint --> ox["oxlint"]
    lint --> types["typecheck"]
    test --> testTool(["Unit tests"])
    ld --> unused["knip"]
    ox --> oxTool(["Lint rules"])
    types --> typeTool(["Types"])
    unused --> normal(["Unused code"])
    unused --> prod(["Unused code in production"])
    style all fill:#4a6a8a,color:#fff
    style fast fill:#6b7b5e,color:#fff
    style deep fill:#7a6a8a,color:#fff
```

- **While editing**: `just lint-ts` runs Oxlint and type checking. `just check-ts` adds Oxfmt and unit tests. If the inputs have not changed since a successful routine run, `just check-deep-ts` adds only Knip
- **Scope**: `just lint-all-ts` checks lint, types and unused code. `just check-all-ts` also checks formatting and runs tests. Both use the checked-in declarations and skip the site build
- **Across products**: Run `just check-all` to reproduce the pull request checks. Run broad checks once on the combined revision. For changes to Vite configuration, docs or tooling, also run the corresponding `build-web`, `build-docs` or `check-dev` task
- **Cost**: Measure elapsed time, peak memory and disk use for a cold build, a warm edit and a new worktree. Keep tasks that need a fresh workspace compilation out of routine checks. Run long simulations, threaded WebAssembly tests, CLI comparisons and network audits separately

## Compose recipes from leaves

A **leaf** runs one operation and has no dependencies. A **group** lists dependencies and has no shell commands. If a task needs setup, give the setup and the operation their own leaves. For example, `test-ts` runs `_install-js` before `_bun-tests`. A Rust-only check skips both.

This excerpt shows the commands for two Rust leaves and the dependencies of the groups. It omits the remaining leaf bodies, environment settings and logging.

```just
fmt-check-rs:
    cargo fmt --all --check

lint-rs:
    CARGO_BUILD_WARNINGS=deny cargo clippy --locked --workspace --all-targets --keep-going

[parallel]
check-all-ts: check-ts check-deep-ts
[parallel]
check-ts: fmt-check-ts lint-ts test-ts
check-deep-ts: lint-deep-ts

[parallel]
lint-all-ts: lint-ts lint-deep-ts
[parallel]
lint-ts: oxlint typecheck
lint-deep-ts: knip

fmt-check-ts: _install-js _oxfmt
oxlint: _install-js _astro-sync _oxlint
typecheck: _install-js _astro-sync _types
test-ts: _install-js _bun-tests
knip: _install-js _knip _knip-production

[parallel]
check-all-rs: check-rs check-deep-rs
[parallel]
check-rs: fmt-check-rs lint-rs test-rs
check-deep-rs: lint-deep-rs prebuilt-libs-check
lint-all-rs: lint-rs lint-deep-rs
lint-deep-rs: dylint deny shear

[parallel]
check-all-wasm: check-wasm check-deep-wasm
check-wasm: lint-wasm
lint-wasm: lint-wasm-st lint-wasm-mt
check-deep-wasm: test-wasm
test-wasm: _install-js _compile-wasm _smoke

[parallel]
check-all: check check-deep
[parallel]
check: check-rs check-ts check-wasm check-other
[parallel]
check-deep: check-deep-rs check-deep-ts check-deep-wasm check-deep-other
check-all-other: check-other check-deep-other
check-other: fmt-check-other check-metadata test-preview-comments
check-metadata: fixtures-check kache-input-audit-check boilerplate-check
check-deep-other: lint-deep-other generated-check
generated-check: _install-js _compare

lint-all: lint lint-deep
lint: lint-rs lint-ts lint-wasm
lint-deep: lint-deep-rs lint-deep-ts lint-deep-other
lint-deep-other: lint-shell lint-docker lint-workflows
test: test-rs test-ts test-preview-comments
```

- **One definition**: Share a leaf wherever the same operation occurs. For example, `check-rs` and `lint` both refer to `lint-rs`. A group may set order, concurrency and arguments. Keep membership in the dependency graph so that a dry run can show every selected task
- **Setup cost**: Only JavaScript consumers install packages. Only tasks that read Astro types need the sync step. WebAssembly compilation and the single-threaded smoke test belong to the deep tier because linking a cold module can be expensive
- **Shared prerequisites**: Identify each operation by invocation, recipe and arguments. Run it once per invocation. Return its exit status to all consumers, including on failure. Report the failure once, block dependent work and allow a fresh attempt on the next invocation
- **Bound parallel work**: Use `[parallel]` for independent siblings and ordered dependencies for prerequisites and writes. Limit recipe concurrency with `--jobs` and tool concurrency separately. Account for Cargo, nextest and Bun workers within one budget. Serialize memory-heavy builds on constrained hosts
- **Preserve diagnostics**: Each leaf reports its own failure and log. A generic runner may collect results but must not select tasks. With `just` 1.58.0 and four parallel consumers, a shared install can run once on success but four times on failure. With two independent failures, the final error can name only one
- **Enforce the rule**: Inspect `just --dump --dump-format json`. Reject a recipe with both dependencies and a body, a group with no leaves or an indirect shell dispatch. Verify the selected leaves with stand-ins, including two failures and a failed shared prerequisite. Repeat with one and several worker slots

Keep writes separate. `fix: lint-fix fmt` applies routine fixes. `fix-deep: dylint-fix fmt-rs` applies only Dylint fixes and formats the result. `fix-all: lint-fix dylint-fix fmt` runs both passes before formatting once. A failed step stops dependent writes.

## Tools behind the checks

- **Rust**: Routine checks run Clippy with warnings denied and use cargo-nextest for tests. Deep checks add `just dylint` for custom, Trail of Bits and Mordant rules and unused public items across crates. Review increases to the Mordant baseline. Keep long simulations in `just test-slow-rs`
- **TypeScript**: `just lint-ts` combines type-aware Oxlint with `bun check -b`. Check import boundaries, copied contracts, timeouts and ineffective tests. `just knip` checks unused files, exports and dependencies in both regular and production modes
- **Supporting checks**: Run cargo-deny for licenses, sources and bans, cargo-shear for unused dependencies, ShellCheck and shfmt for Bash, Taplo for TOML, Hadolint for Dockerfiles and actionlint for workflows. Require a reason for each narrow suppression
- **Application tests**: Use `bun test --parallel` with isolated files and a fixed seed. Reuse the Vite build transforms for icons and patched packages in the [Bun loader](../../dev/test/setup.ts). In a comparison of the same 518 TreeTime tests, Bun took 1.66 to 1.76 seconds and Vitest with default settings took 3.56 to 4.08 seconds. Measure each suite separately
- **Test ownership**: Test rules in memory at their owner. Use seeded properties, boundary examples and independent references. Reserve Playwright for browser behavior and Node's test runner for Oxlint plugins. Fail empty test selections
- **Reference data**: Register fixture sources, owners and regeneration commands. Use `just smoke` to compare CLI outputs with a named revision. A byte comparison detects changes but cannot establish correctness
- **Separate reports**: Keep `coverage` (cargo-llvm-cov and Bun), `mutants` (cargo-mutants), `duplication` (jscpd) and `review-suppressions` outside routine checks. `just hawk` checks which public items other crates can reach. Run it separately from both check tiers
- **Read-only checks**: Never repair a tracked input during verification. Verify promised artifacts exist. Distinguish a task that failed from one blocked by a failed prerequisite

## Run with and without caching

Use **kache** as the only optional Rust compiler cache. For example, `DEV_KACHE= just build` forces plain compilation and `DEV_KACHE=1 ./dev/docker/run just build` requests cached compilation in Docker. Both settings work in either environment. A cold run also needs empty build directories and stores.

| Environment        | `DEV_KACHE=` or unset                  | `DEV_KACHE=1`                                                | Independent of kache                                       |
| ------------------ | -------------------------------------- | ------------------------------------------------------------ | ---------------------------------------------------------- |
| Local host         | Plain Cargo under `.build/host/`       | Audited host store, separate targets                         | User Cargo and Bun homes                                   |
| Local Docker       | Plain Cargo under `.build/container/`  | Audited container store, separate targets                    | Builder image and container downloads                      |
| CI build container | Clean build for comparison or fallback | Restore eligible job stores, disable incremental compilation | Restore sources and image layers separately                |
| CI host            | Run checks on downloaded artifacts     | No compilation in artifact-only jobs                         | Native build jobs follow the host rules with fresh outputs |

| Work                                  | What may be reused                                                         | What must execute                                 |
| ------------------------------------- | -------------------------------------------------------------------------- | ------------------------------------------------- |
| CLI, server, addon, tests, generators | Compatible compilation units. Keep local incremental state in the worktree | Requested tests, generators and comparisons       |
| Clippy                                | Separate driver store and lint targets                                     | Native and all shipped WebAssembly configurations |
| Dylint, Hawk, coverage                | Downloads only, disable compiler caching and incremental compilation       | Analysis or instrumentation                       |
| Cross builds and WebAssembly          | One store per image, compiler, target and mode with incompatible flags     | Linkage, exports and runtime checks               |
| Web UI and docs                       | Locked Bun downloads and verified build-tool caches                        | Vite and Astro production builds                  |
| Desktop and Python                    | Electron downloads and locked Python packages                              | Packaging and installed-product tests             |
| CLI comparisons                       | Complete snapshots keyed by source, inputs and case                        | Compare outputs. Rerun for determinism            |

- **Activation**: `just cache-status` reports requested and effective mode, reason, image, compiler and paths. Only `DEV_KACHE=1` requests kache. Fall back visibly on an unusable optional store or conflicting wrapper. Fail on invalid output from `CACHE_ROOT_COMMAND`
- **Correctness**: `just kache-input-audit` discovers build scripts and procedural macros. Record external reads, source identities and reviews. Commit all inputs and digests. For projects offering kache, a missing or stale audit disables caching and fails `just check`, even with caching off locally
- **Identity**: Reuse compatible entries across dependency changes. Include tool pins, image and compiler settings in the key. Put `cargo` and `cargo-kache` beside each other under each build root. `just clean` affects only the selected checkout and cache mode
- **Sharing**: Use [dev/cache-env](../../dev/cache-env) to locate project caches under the main checkout's `.cache/` or the absolute root returned by `CACHE_ROOT_COMMAND`. Keep host and Docker stores separate. Lock concurrent installs and use Bun's copy backend before patching. Never restore another CI job's entire `.build/`
- **Cost**: Measure cold, warm, edited and new-worktree runs with transfers included. Budget all stores, snapshots, image tags and layers together. Drop CI archives that cost more to restore than they save
- **CI keys**: Key source downloads by lockfile. Key compiler archives by job, target, image and toolchain. Allow partial matches only when the consumer checks each entry. Include the full patch contents in installed-package keys and require an exact match

## Build and publish in CI

- **Builder**: [dev/docker/run](../../dev/docker/run) selects a Docker Buildx image by the digest of its Dockerfile, ignore file, scripts, resolved tools, archive locks, platform and arguments. Reuse locally, then pull, then build. Verify downloads and place stable layers first
- **Isolation**: Mount the checkout at its host path and Git metadata read-only. Run as the caller, drop capabilities and forward signals. Use bridge networking. For servers, reserve ports on the host and publish only those ports on loopback. Use `--network=none` for prepared offline builds
- **Pull requests**: Run the same checks as local `just check-all`. GitHub Actions may split that graph across jobs. Verify that the union of their checks equals `check-all`. Keep Hawk, long simulations, network audits and site deployments outside both. Cancel superseded checks but let sibling jobs finish
- **Cross-compilation**: `just cross` starts target images from the host and divides the CPU budget. Use [one target list](../../dev/cross/targets) for dependency checks, builds, linkage and runtime tests. Exercise Linux GNU and musl, macOS and Windows builds on native runners, supported distributions and emulated baseline CPUs where applicable
- **Distribution**: Resolve one revision and build each target once. Test, checksum, attest and package that artifact. Require checks and promised targets for stable releases. [TreeTime nightlies](../../.github/workflows/nightly.yml) publish available binaries independently of checks. Derive installation instructions from actual uploads
- **Sites**: Build web and docs separately. Give deployment jobs short-lived credentials and separate preview and production roles. Verify the revision before publishing. Fork pull requests build without deployment
- **Runtime images**: Package the shipped Linux binaries without recompiling. TreeTime uses glibc for Debian and static musl for Alpine and scratch. Check each published platform with a real input

## Maintain one implementation

- **One upstream**: Keep common recipes, wrappers, lint code and CI templates in one versioned repository. Commit a snapshot, its revision and managed file hashes in each consumer. The root `justfile` imports shared recipes. A normal checkout needs no extra fetch
- **Update**: Fix shared code upstream. Run `just boilerplate-update <revision>` in each project. Reject local edits to managed files. Update locks, audit records and generated outputs, then run `just check-dev` and the affected workflows
- **Clean clone**: Test `just setup cli` and `just build` without Bun, Node, Docker or lint tools. Compare equivalent host and Docker products. Run cached, plain and cached again in two worktrees. Verify actual reuse and invalidation after tool, patch and build-script changes
- **Failure tests**: Make a declaration stale, omit a fixture and simulate a missing target. Check each affected task's exit status, diagnostic, tracked files and release contents
- **Workflow changes**: Migrate the command, tool, configuration, dependencies, CI job and documentation together. Compare inputs, diagnostics and products before switching
- **Check for drift**: Run `just boilerplate-check` in `just check`. Verify the recorded files and pins offline. Compare installed revisions across projects on updates. Each exception needs a technical reason, owner, test and removal condition

## Project migrations

Use the same tool for the same task in every project. A matching command name alone does not ensure that local builds, CI and releases use the same inputs or produce the same results. Paths in each section refer to that project's repository.

### TreeTime

#### Setup and builds

- **CLI**: Split `just setup cli` from the full setup. Test the `rust` branch clone on a host without Docker or Bun. Make `just build` build the primary CLI. Map `just build-release treetime` to `just build release` and `just build-dist treetime` to `just build dist`
- **Tools**: Use the same Bun version in `package.json` and `.config/mise.toml`. The full setup must also install the threaded WebAssembly toolchain, Emscripten and the target archives
- **Native libraries**: Check all six tree-building libraries and their runtimes against the target manifests with [dev/prebuilt-libs-check](../../dev/prebuilt-libs-check). Compare the libraries the build finds with the features the distribution promises
- **Compiler cache**: Give plain and cached builds sibling directories. Alternate cached, plain and cached builds for one cross target. Verify that cleaning one directory leaves the other intact and that profiling selects the binary just built

#### Local and pull request checks

- **Composition**: The [justfile](../../justfile) defines `fmt` and `fix` through dependencies, but `check` and `lint` send overlapping lists to [dev/run-checks](../../dev/run-checks). At TreeTime revision `3b91c3274`, 43 of 118 recipes mix dependencies and commands. Split these recipes and keep a failure log for each leaf
- **Check selection**: Local `just check-all` includes Hawk. The [pull request workflow](../../.github/workflows/cli.yml) skips it. Use the same full set in both places, with Dylint in the deep Rust checks and Hawk available separately. Verify that `just check-all-ts` selects only the TypeScript checks and their prerequisites
- **Generated files**: Run the WebAssembly smoke test and `generated-check` together with a stale tracked declaration. The smoke build must leave the declaration intact so the comparison fails regardless of execution order

Related issues:

- [kb/issues/N-dev-recipe-groups-and-ci-select-different-checks.md](../issues/N-dev-recipe-groups-and-ci-select-different-checks.md)
- [kb/issues/M-dev-wasm-smoke-overwrites-checked-declaration.md](../issues/M-dev-wasm-smoke-overwrites-checked-declaration.md)

#### Products and releases

- **Web**: Map `just build-web` to `just build-web http` and `just build-web2` to `just build-web wasm`. Test the HTTP backend separately. Exercise the worker with each WebAssembly module
- **Desktop and reference**: Test the installed Electron package offline. Run the Python reference with its Pixi lock and fixed OpenBLAS thread count
- **Nightlies**: Verify a partial release. List only the binaries and image platforms that were published, even when their uploads finish independently

### TreeKnit

#### Shared tooling and checks

- **Build modes**: Map `just build prod` to `just build dist`. Compare the shipped CPU flags, linked libraries and binary output location
- **Compiler cache**: Include `.config/kache-audit.sources` in the checkout. The audit reads this file before it can enable reuse. Verify a cache hit in a second worktree of a clean clone and a miss after a build input changes
- **Shared fixes**: TreeKnit `8f73962` and TreeTime `3b91c3274` differ at 27 of 248 common paths in `dev/lints/`, `dev/run-checks` and `dev/review-suppressions`. Keep policy differences in project settings. Apply one shared fix to both projects and verify that the project settings survive the update
- **CI**: Compare the checks selected by all pull request jobs with local `just check-all`. A production web build must leave the tracked WebAssembly declaration unchanged while `generated-check` compares it

See [kb/issues/N-dev-shared-tools-have-no-common-update-source.md](../issues/N-dev-shared-tools-have-no-common-update-source.md).

#### Tests and packaging

- **TypeScript**: Move Vitest tests to Bun. Vitest loads Vite plugins directly, so check transformed imports, test discovery and lint diagnostics with the Bun loader
- **Distribution**: Test the CLI on supported distributions. Install and import the binary wheels on each supported Python version. Verify the Bioconda package and the checks required for a stable release

### PanGraph

#### Commands and Python packages

- **Tasks**: Move Make targets and Cargo aliases into the root `justfile`. Use `dev/docker/run` in place of `dev/dev` for container execution. Map `make codegen` to `just gen` and use the same generators for `just generated-check`
- **Python**: Use uv for the environment and lockfile, Ruff for linting and formatting, and pytest for the installed package. Compare dependency resolution with pip and lint coverage with Flake8
- **Schema**: The Python reader imports `pangraph_schema.py`, which accepts nonnumeric map keys where `packages/pangraph-schemas/Pangraph.schema.json` requires digits. Generate the schema that the reader imports. Install the PyPI wheel outside the source tree and check both a valid numeric key and an invalid nonnumeric key

#### Documentation

- Move the Docusaurus site to Astro. Check public paths, anchors, version links and generated references against the published site

### Nextclade

#### Development tools and caches

- **Commands**: Move Make tasks to the root `justfile` and container startup from `docker/dev` to `dev/docker/run`. Put tool versions in mise. Verify that changing a resolved tool version changes the image key
- **TypeScript**: Move ESLint rules to Oxlint, formatting from Prettier to Oxfmt and Vitest tests to Bun. Compare rule violations, transformed imports and test results before switching CI
- **Caching**: Change a patch without changing the lockfile. Verify that the installed package and the web build use the patched code. Check the files the build actually writes: the Next.js static export puts its webpack cache in `.next/cache`, outside the export directory

#### WebAssembly and published sites

- **WebAssembly**: Use Cargo and wasm-bindgen for both development and distribution. Compare each profile with its current build, including the production wasm-pack output. Verify exports and load the worker from the static site
- **Web**: Move the Next.js static export to Vite. Verify public routes, metadata, translations and tree views at both staging and release URLs
- **Docs**: Move Sphinx pages to Astro. Check redirects, versioned links and anchors from the published documentation
