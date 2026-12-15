# TreeTime task runner: `just` lists every recipe by group.
#
# Recipes run the tools pinned in .config/mise.toml, on the host after `mise install` or
# in the build container through `dev/docker/run just <recipe>`. Before a change
# is merged, `just check-all` must pass.
#
# Naming: a leaf recipe runs one tool in one mode. The suffix `-rs`, `-wasm`, or
# `-ts` names the toolchain of a leaf: Rust, Rust for WebAssembly, or TypeScript
# (Bun); tools that serve one toolchain only, such as dylint or knip, keep their
# own name. A recipe without
# a language suffix combines the leaves of both toolchains and calls no tool
# itself. The suffix `-all` adds the slow tools to the fast set of the same name:
# `fix` and `fix-all`, `lint` and `lint-all`, `check` and `check-all`.

set minimum-version := "1.58.0"
set default-list
set dotenv-load
set positional-arguments
set shell := ["mise", "exec", "--", "bash", "-euo", "pipefail", "-c"]
set script-interpreter := ["mise", "exec", "--", "bash", "-euo", "pipefail"]

export CARGO_TERM_QUIET := "true"
export NEXTEST_NO_TESTS := "fail"

# Caches. dev/cache-env names the cache folders under .cache/ of the main
# worktree, so the checkout and all its worktrees share them, or under the root
# that CACHE_ROOT_COMMAND names. Host builds get the host kache folder here and
# keep the cargo home and the Bun cache of the user; in the container,
# dev/docker/run sets the container folders, so host and container builds never
# share a cache. A `just` that a recipe starts takes the kache folder from the
# environment that its parent exports.
container := env("TREETIME_CONTAINER", "")
nested := env("TREETIME_JUST_NESTED", "")
export TREETIME_JUST_NESTED := "1"
cache_env := if env("DEV_KACHE", "") != "1" { "" } else if container != "" { "" } else if nested != "" { "" } else { shell('"$1/dev/cache-env" --side host', justfile_directory()) }

# The optional kache compiler cache. Audited build and clippy passes use kache
# (dev/kache-rustc), which reads its settings from .config/kache.toml. Dylint,
# hawk, and coverage always compile without kache, because a cache hit skips
# their analysis passes.
#
# The kache folder holds one store per compiler driver and toolchain, because
# kache does not check its compiler drivers: build-<toolchain> and
# clippy-<toolchain>, the same for the nightly of the threaded WebAssembly build,
# and the stores of the WebAssembly image with the prefix wasm-. The folder name
# holds the kache version and the digest of its release, so two kache builds
# never share a store. Every build of a checkout and its worktrees shares the
# stores, also across dependency updates: kache keys each compile by its inputs
# and dependencies, and by the key salt of dev/kache-input-audit, a digest of
# the tool pins and the Cargo and kache configuration, so a tool update gives
# every compile a new key, and kache evicts the old entries at its size limit.
#
# DEV_KACHE=1 enables audited kache builds in separate target folders: only
# while dev/kache-input-audit.toml matches the build inputs, which `just check`
# requires (kache-input-audit-check).
kache_root := if cache_env != "" { replace_regex(cache_env, '(?s)^(?:.*\n)?TREETIME_KACHE_ROOT=([^\n]*).*$', '$1') } else { env("TREETIME_KACHE_ROOT", "") }
kache_salt := if env("DEV_KACHE", "") != "1" { "" } else if kache_root == "" { "" } else if env("RUSTC_WRAPPER", "") == "" { shell('"$1/dev/kache-input-audit" --check ${2:+--quiet} || true', justfile_directory(), nested) } else if env("RUSTC_WRAPPER", "") == justfile_directory() / "dev/kache-rustc" { shell('"$1/dev/kache-input-audit" --check ${2:+--quiet} || true', justfile_directory(), nested) } else { shell('printf "%s\n" "kache is off: keeping your RUSTC_WRAPPER" >&2') }
kache_active := if kache_salt == "" { "" } else { kache_root }
target_suffix := if kache_active != "" { "/kache" } else { "" }
rust_toolchain := replace_regex(read("rust-toolchain.toml"), '(?s)^.*\nchannel = "([^"]+)".*$', '$1')
kache_image := if env("CROSS_COMPILE", "") == "wasm32-unknown-emscripten" { "wasm-" } else { "" }
export TREETIME_KACHE_ROOT := kache_root
export KACHE_CONFIG := if kache_active != "" { justfile_directory() / ".config/kache.toml" } else { env("KACHE_CONFIG", "") }
export KACHE_HOST_CONFIG := if kache_active != "" { "" } else { env("KACHE_HOST_CONFIG", "") }
export KACHE_KEY_SALT := if kache_active != "" { kache_salt } else { env("KACHE_KEY_SALT", "") }
export RUSTC_WRAPPER := if kache_active != "" { justfile_directory() / "dev/kache-rustc" } else if env("RUSTC_WRAPPER", "") == justfile_directory() / "dev/kache-rustc" { "" } else { env("RUSTC_WRAPPER", "") }
export KACHE_CACHE_DIR := if kache_active != "" { kache_active / (kache_image + "build-" + rust_toolchain) } else { env("KACHE_CACHE_DIR", "") }
lint_kache_env := if kache_active != "" { "KACHE_CACHE_DIR=" + quote(kache_active / (kache_image + "clippy-" + rust_toolchain)) } else { "" }
wasm_mt_kache_env := if kache_active != "" { "KACHE_CACHE_DIR=" + quote(kache_active / (kache_image + "build-" + wasm_threads_toolchain)) } else { "" }
wasm_mt_lint_kache_env := if kache_active != "" { "KACHE_CACHE_DIR=" + quote(kache_active / (kache_image + "clippy-" + wasm_threads_toolchain)) } else { "" }

# Build output of the checkout. dev/docker/run points TREETIME_BUILD_DIR at
# .build/container, so host and container artifacts, which link against
# different system libraries, never mix. Builds and tests share one cargo target
# directory; clippy, dylint, and hawk each have their own, so a lint never waits
# on the build lock. The lint libraries in dev/lints build with their own pinned
# nightly into dev-lints.
build_dir := env("TREETIME_BUILD_DIR", justfile_directory() / ".build/host")
export CARGO_TARGET_DIR := (build_dir / "cargo") + target_suffix
lint_target_dir := (build_dir / "lint") + target_suffix
dylint_target_dir := build_dir / "dylint"
hawk_target_dir := build_dir / "hawk"
dev_lints_target_dir := build_dir / "dev-lints"
lint_env := "CARGO_TARGET_DIR=" + quote(lint_target_dir) + " " + lint_kache_env
uncached_env := "RUSTC_WRAPPER= CARGO_INCREMENTAL=0"

# The dylint driver, shared by the check, fix, and baseline recipes. It loads
# the lint libraries of [workspace.metadata.dylint] in Cargo.toml, which read
# their settings from dylint.toml. The pub_unused_in_workspace lint leaves one
# record per compiled crate in the pub-unused directory, and pub-unused-report
# reads them after the check pass. Mordant lists the crates over the committed
# baseline in over-baseline.txt. cargo dylint prints the build output of its
# driver and lint libraries, so a failed build shows its error.
pub_unused_env := "CUSTOM_LINTS_PUB_UNUSED_DIR=" + quote(dylint_target_dir / "pub-unused")
dylint_cmd := uncached_env + " CARGO_TARGET_DIR=" + quote(dylint_target_dir) + " " + pub_unused_env + " cargo dylint --all"
dylint_cargo_args := "--quiet --locked --workspace --all-targets"

# Lint levels of the driver: lints that only one library declares are unknown
# to the others. Every lint of the custom library is on, the comment lint
# no_comments included.
dylint_rustflags := "-A unknown_lints"
dylint_over_baseline := dylint_target_dir / "mordant/over-baseline.txt"

# Library crates whose public API is an external boundary, skipped by both
# unused-public-code checks (hawk and pub-unused-report): the shared utility and
# file-format libraries publish a complete API for reuse, and the `#[napi]`
# surface of the Node addon and the `#[wasm_bindgen]` surface of the WebAssembly
# back end are consumed by JavaScript. The test-infrastructure crates serve only
# test targets, which neither check counts as users.
public_api_crates := "treetime_utils util_newick util_phyloxml util_augur_node_data_json util_usher_mat app_napi app_wasm treetime_validation treetime_analytical treetime_simulation"

# Cargo with the seven-day minimum publish age of new dependency releases. The
# setting is unstable in the pinned Rust (stable from 1.100), so the dependency
# recipes enable it for their resolution only; RUSTC_BOOTSTRAP=1 allows unstable
# Cargo features on a stable toolchain.
cargo_min_age := "RUSTC_BOOTSTRAP=1 cargo -Zmin-publish-age --config 'registry.global-min-publish-age=\"7 days\"'"
hawk_toolchain := trim(read("dev/docker/files/hawk-toolchain"))

# The nightly of the threaded WebAssembly build, which rebuilds std with atomics
# (`-Zbuild-std` in dev/cargo/wasm-mt.toml). The threaded build and its clippy
# run use their own target folders, because their std differs from the std of
# the other builds.
wasm_threads_toolchain := trim(read("dev/docker/files/wasm-threads-toolchain"))
wasm_mt_target_dir := CARGO_TARGET_DIR / "wasm-mt"

# The cargo settings of the threaded WebAssembly build. The development image
# adds /.cargo/wasm-mt-env.toml, which points pkg-config at the threaded
# OpenBLAS archive (dev/docker/files/install-image-libraries).
wasm_mt_config := "--config=dev/cargo/wasm-mt.toml" + if path_exists("/.cargo/wasm-mt-env.toml") == "true" { " --config=/.cargo/wasm-mt-env.toml" } else { "" }

# The package that emcc and wasm-bindgen write for the WebAssembly back end of
# the web2 app: the single-threaded module in st/ and the threaded module in mt/,
# each a JavaScript module and a WebAssembly binary under the names that emcc
# gives them in its link folder (dev/wasm-link-dir), and the TypeScript
# declarations that both modules share. The threaded JavaScript starts its
# pthread workers from its own file name, so the recipes copy the files of the
# link folder instead of the `app-wasm.js` that cargo renames. Only the
# declarations are committed (`just gen wasm-types`).
# The build modes: dev and release are the cargo profiles of the same name; prod,
# the shipped build, is the cargo profile dist. Cargo writes the dev profile to
# the debug folder.
wasm_pkg := "packages/app-wasm/pkg"

# Reason of the React 19 pin, printed by lint-ts when the catalog leaves 19.x.
react_pin_reason := "Auspice runs in-process and is verified only on React 19"

# Groups of the full gate, one CI job each (`just check-group <group>`). Hawk
# needs a second full compilation and runs locally only.
checks_format := "fmt-check-rs fmt-check-ts fmt-check-other lint-shell lint-docker lint-workflows deny shear fixtures-check prebuilt-libs-check kache-input-audit-check"
checks_clippy := "lint-rs lint-wasm lint-wasm-mt"
checks_dylint := "dylint"
checks_tests := "test-rs test-wasm test-preview-comments"
checks_generated := "generated-check"
checks_typescript := "typecheck lint-ts knip test-ts"
checks_hawk := "hawk"
check_fast := "fmt-check-rs fmt-check-ts fmt-check-other lint-rs lint-wasm lint-wasm-mt lint-ts typecheck fixtures-check kache-input-audit-check"
check_full := checks_format + " " + checks_clippy + " " + checks_dylint + " " + checks_tests + " " + checks_generated + " " + checks_typescript + " " + checks_hawk
lint_fast := "lint-rs lint-wasm lint-wasm-mt lint-ts"
lint_full := "lint-rs lint-wasm lint-wasm-mt lint-ts typecheck dylint hawk knip deny shear lint-shell lint-docker lint-workflows"
dockerfiles := "dev/docker/*.dockerfile"

alias b := build
alias br := build-release
alias bd := build-dist
alias bp := build-profiling
alias r := run
alias rr := run-release
alias t := test-rs
alias tu := test-unit-rs
alias ti := test-integration-rs
alias sm := smoke
alias l := lint-rs
alias lf := lint-fix
alias f := fmt
alias fc := fmt-check

# Fast checks: formatting, clippy, TypeScript types and lints, fixture registry, kache input audit record, in parallel
[group("check")]
check: _js
    JS_READY=1 dev/run-checks {{ check_fast }}

# Every check, in parallel; slow
[group("check")]
check-all: _js
    JS_READY=1 dev/run-checks {{ check_full }}

# One group of check-all, serially with streamed output: just check-group <format|clippy|dylint|tests|generated|typescript|hawk>
[group("check")]
check-group group: _js
    recipes="$(just --evaluate "checks_$1")"; JS_READY=1 dev/run-checks --serial ${recipes}

# Lints and tests of the lint libraries and oxlint plugins in dev/lints and tests of the shell libraries in dev/lib, keep-going; outside check and check-all
[group("check")]
check-dev: _js
    JS_READY=1 dev/run-checks --serial lint-dev-rs test-dev-rs lint-dev-ts test-dev-ts test-dev-sh

# Apply the fast automatic lint fixes (clippy, oxlint), then format; stage your changes first
[group("check")]
fix: lint-fix fmt

# Apply every automatic lint fix, dylint included, then format; stage your changes first
[group("check")]
fix-all: lint-fix dylint-fix fmt

# Install development tools and JavaScript dependencies. Use `just setup cli` for the CLI alone
[arg("scope", pattern="cli|all")]
[env("MISE_EXEC_AUTO_INSTALL", "0")]
[group("setup")]
[script]
setup scope="all":
    if [[ -z "${TREETIME_CONTAINER:-}" ]]; then
      rustup toolchain install
    fi
    if [[ "$1" == cli ]]; then
      if [[ -z "${TREETIME_CONTAINER:-}" ]]; then
        mise install just protoc openblas liblzma {{ if env("DEV_KACHE", "") == "1" { "github:kunobi-ninja/kache" } else { "" } }} \
          phylo-runtime phylo-openmp phylo-cmaple phylo-fasttree phylo-iqtree \
          phylo-raxml8 phylo-raxmlng phylo-veryfasttree
      fi
      exit 0
    fi
    if [[ -z "${TREETIME_CONTAINER:-}" ]]; then
      RUSTUP_TOOLCHAIN={{ quote(rust_toolchain) }} mise install
      for dir in dev/lints/*/; do
        (cd "${dir}" && rustup toolchain install)
      done
      rustup toolchain install {{ hawk_toolchain }} --profile minimal --component rustc-dev,llvm-tools-preview,rust-src
    fi
    just _js

# Build the CLI (dev profile). Pass --workspace to build all crates
[env("MISE_EXEC_AUTO_INSTALL", "0")]
[group("build")]
build +args="--bin=treetime":
    cargo build --locked "$@"

# Build a binary (release profile: optimized, fast to rebuild) and copy it to .out/: just build-release treetime
[group("build")]
build-release bin="treetime" *args:
    cargo build --locked --release --bin {{ quote(bin) }} "${@:2}"
    mkdir -p .out && cp {{ quote(CARGO_TARGET_DIR / "release" / bin) }} .out/

# Build a binary as shipped (dist profile: fat LTO) and copy it to .out/: just build-dist treetime
[group("build")]
build-dist bin="treetime" *args:
    source dev/lib/dist-flags.sh && export_dist_flags binary && cargo build --locked --profile=dist --bin {{ quote(bin) }} "${@:2}"
    mkdir -p .out && cp {{ quote(CARGO_TARGET_DIR / "dist" / bin) }} .out/

# Build a binary (profiling profile: dist with full debug info)
[group("build")]
build-profiling bin="treetime" *args:
    source dev/lib/dist-flags.sh && export_dist_flags binary && cargo build --locked --profile=profiling --bin {{ quote(bin) }} "${@:2}"

# Build the CLI with jemalloc heap profiling (profiling-heap profile); see "Heap profiles" in docs/en/development/performance.md
[group("build")]
build-profiling-heap *args:
    source dev/lib/dist-flags.sh && export_dist_flags binary && cargo build --locked --profile=profiling-heap --package=app-cli --features=heap-profiling --bin=treetime "$@"

# Build the Node addon of the desktop app and copy it to packages/app-napi/app-napi.node: just build-napi [dev|dist]
[group("build")]
build-napi profile="dev":
    {{ if profile == "dev" { "" } else { "source dev/lib/dist-flags.sh && export_dist_flags addon &&" } }} cargo rustc --locked -p app-napi --lib --crate-type=cdylib --profile {{ quote(profile) }}
    cp {{ quote(CARGO_TARGET_DIR / (if profile == "dev" { "debug" } else { profile }) / "libapp_napi.so") }} packages/app-napi/app-napi.node

# Build the single-threaded WebAssembly back end of the web2 app into packages/app-wasm/pkg/st/: just build-wasm [dev|release|prod]; prod, as shipped, uses the dist profile
[group("build")]
[script]
build-wasm mode="dev": (_compile-wasm mode)
    out={{ quote(CARGO_TARGET_DIR / "wasm32-unknown-emscripten" / (if mode == "dev" { "debug" } else if mode == "prod" { "dist" } else { mode })) }}
    link="$(dev/wasm-link-dir "${out}")"
    mkdir -p {{ wasm_pkg }}/st
    cp "${link}/app_wasm.js" "${link}/app_wasm.wasm" {{ wasm_pkg }}/st/
    cp "${link}/app-wasm.d.ts" {{ wasm_pkg }}/app_wasm.d.ts

# Build the threaded WebAssembly back end of the web2 app into packages/app-wasm/pkg/mt/: just build-wasm-mt [dev|release|prod]; fails when its exports differ from the declarations of the single-threaded build
[group("build")]
[script]
build-wasm-mt mode="dev": (_compile-wasm-mt mode)
    out={{ quote(wasm_mt_target_dir / "wasm32-unknown-emscripten" / (if mode == "dev" { "debug" } else if mode == "prod" { "dist" } else { mode })) }}
    link="$(dev/wasm-link-dir "${out}")"
    if ! cmp -s "${link}/app-wasm.d.ts" {{ wasm_pkg }}/app_wasm.d.ts; then
      printf 'The threaded module declares other exports than %s. Run `just build-wasm` or `just gen wasm-types` after a change of the exports.\n' {{ quote(wasm_pkg / "app_wasm.d.ts") }} >&2
      exit 1
    fi
    mkdir -p {{ wasm_pkg }}/mt
    cp "${link}/app_wasm.js" "${link}/app_wasm.wasm" {{ wasm_pkg }}/mt/

# Cross-compile shipped (dist profile) binaries in the cross images (host only, needs Docker): just cross [--target=<triple>]
[group("build")]
cross *args:
    dev/cross/all "$@" treetime

# Cross-compile the Node addon of the desktop app (dist profile) for the Electron targets (host only, needs Docker): just cross-napi [--target=<triple>]
[group("build")]
cross-napi *args:
    dev/cross/all --lib "$@" app-napi

# Run a binary (dev profile): just run treetime ancestral --help
[env("MISE_EXEC_AUTO_INSTALL", "0")]
[group("run")]
run bin *args:
    args=("${@:2}"); [[ "${args[0]:-}" != "--" ]] || args=("${args[@]:1}"); cargo run --locked --bin {{ quote(bin) }} -- ${args[@]+"${args[@]}"}

# Run a binary (release profile): just run-release treetime ancestral --help
[group("run")]
run-release bin *args:
    args=("${@:2}"); [[ "${args[0]:-}" != "--" ]] || args=("${args[@]:1}"); cargo run --locked --release --bin {{ quote(bin) }} -- ${args[@]+"${args[@]}"}

# Run a binary (dev-opt profile: dev with optimized workspace crates): just run-dev-opt treetime timetree ...
[group("run")]
run-dev-opt bin *args:
    args=("${@:2}"); [[ "${args[0]:-}" != "--" ]] || args=("${args[@]:1}"); cargo run --locked --profile=dev-opt --bin {{ quote(bin) }} -- ${args[@]+"${args[@]}"}

# Run an example (release profile): just example validation_test
[group("run")]
example name *args:
    cargo run --locked --release --example {{ quote(name) }} -- "${@:2}"

# Rust, TypeScript, and preview comment tests, keep-going
[group("test")]
test: _js
    JS_READY=1 dev/run-checks --serial test-rs test-ts test-preview-comments

# Rust tests (nextest); arguments are nextest filters and options
[group("test")]
test-rs *args:
    cargo nextest run --locked --workspace "$@"

# Slow Rust tests (simulation tests named `test_sim_*`, other long tests named `test_slow_*`), release build, nextest profile `slow`; the PASS and SLOW lines of the default status level show the progress and the duration of each test, and .build/nextest/slow/junit.xml keeps the durations
[group("test")]
test-slow-rs *args:
    cargo nextest run --locked --workspace --cargo-profile release --profile slow "$@"

# Rust unit tests only
[group("test")]
test-unit-rs *args:
    cargo nextest run --locked --workspace --lib "$@"

# Rust integration tests only
[group("test")]
test-integration-rs *args:
    cargo nextest run --locked --workspace --test '*' "$@"

# List Rust tests without running them
[group("test")]
test-list-rs *args:
    cargo nextest list --locked --workspace "$@"

# Smoke test of the WebAssembly back end in Bun: the API of a new back end, and an ancestral run with its outputs
[group("test")]
test-wasm: _js (build-wasm "dev")
    bun packages/app-wasm/smoke.ts

# Smoke test of the threaded WebAssembly back end in Node: the runs of `test-wasm` computed by the threaded module with 2 and with 8 threads; slow, outside every gate
[group("test")]
[script]
test-wasm-mt: _js (build-wasm "dev") (build-wasm-mt "dev")
    # Bun does not start the pthread workers of Emscripten, so Node runs a bundle of the smoke test
    smoke={{ quote(build_dir / "wasm-smoke" / "smoke.mjs") }}
    bun build packages/app-wasm/smoke.ts --target=node --format=esm --outfile="${smoke}" >/dev/null
    # A pthread that fails to start or a deadlocked run never settles, so each invocation has a deadline
    deadline=10m
    for jobs in 2 8; do
      status=0
      timeout --kill-after=30s "${deadline}" node "${smoke}" --jobs="${jobs}" || status=$?
      if [ "${status}" -eq 124 ] || [ "${status}" -eq 137 ]; then
        echo "test-wasm-mt: the smoke test with --jobs=${jobs} did not finish within ${deadline}: a pthread did not start or a run deadlocked" >&2
      fi
      if [ "${status}" -ne 0 ]; then
        exit "${status}"
      fi
    done

# TypeScript tests (bun test, one isolated worker per file)
[group("test")]
test-ts: _js
    bun run --silent test

# Tests of the lint libraries in dev/lints (nextest, in each library's workspace and pinned nightly), keep-going
[group("test")]
[script]
test-dev-rs *args:
    status=0
    for dir in dev/lints/dylint-*/; do (cd "${dir}" && {{ uncached_env }} CARGO_TARGET_DIR={{ quote(dev_lints_target_dir / "test") }} cargo nextest run --locked --workspace --no-tests=pass "$@") || status=1; done
    exit "${status}"

# Tests of the oxlint plugins in dev/lints (node --test, the runner of the oxlint RuleTester)
[group("test")]
test-dev-ts: _js
    node --test 'dev/lints/oxlint/__tests__/test_*.ts' 'dev/lints/oxlint-anti-slop/**/*.test.ts'

# Tests of the shell libraries in dev/lib
[group("test")]
test-dev-sh:
    dev/lib/__tests__/test_env
    dev/lib/__tests__/test_ports
    dev/lib/__tests__/test_cache

# Tests of the preview comment lifecycle and GitHub API operations
[group("test")]
test-preview-comments:
    python3 -m unittest discover -s dev/preview/__tests__ -v

# Smoke-test the fast cases (datasets of at most 100 sequences) against the rust branch (host only, needs Docker): just smoke [--only REGEX] [--against REF]
[group("test")]
smoke *args:
    dev/smoke "$@"

# Smoke-test all cases, every dataset and the slow extra commands, against the rust branch (host only, needs Docker)
[group("test")]
smoke-all *args:
    dev/smoke --tier full "$@"

# Smoke-test the CLI without a baseline: crash, timeout and output checks only (host only, needs Docker)
[group("test")]
smoke-run *args:
    dev/smoke --no-compare "$@"

# Smoke-test again the cases that did not pass in the last run (host only, needs Docker)
[group("test")]
smoke-failed *args:
    dev/smoke --rerun-failed "$@"

# Delete the smoke snapshots of dirty working trees of this checkout other than the current one, and old snapshots of no branch tip
[group("test")]
smoke-prune:
    dev/smoke --prune

# Rust and TypeScript coverage reports, never a gate
[group("report")]
coverage: coverage-rs coverage-ts

# Rust coverage report (cargo-llvm-cov), never a gate
[group("report")]
coverage-rs:
    {{ uncached_env }} cargo llvm-cov nextest --locked --workspace --html --output-dir tmp/coverage/rs
    printf 'Rust coverage: tmp/coverage/rs/html/index.html\n'

# TypeScript coverage report (bun test), never a gate
[group("report")]
coverage-ts: _js
    bun run --silent coverage
    printf 'TypeScript coverage: tmp/coverage/ts/lcov.info\n'

# Mutation testing of the code changed since the fork point (or since `rust`), never a gate
[group("report")]
mutants *args:
    dev/mutants "$@"

# Copy-paste duplication across Rust and TypeScript (jscpd), never a gate
[group("report")]
duplication *args:
    jscpd --config .config/jscpd.json packages "$@"

# Inventory of lint suppressions and other review-sensitive settings
[group("report")]
review-suppressions:
    dev/review-suppressions

# Fast lints: clippy and oxlint, keep-going
[group("lint")]
lint: _js
    JS_READY=1 dev/run-checks --serial {{ lint_fast }}

# Every lint: the fast lints, TypeScript types, the lint libraries, unused code and dependencies, dependency policy, and the shell, Dockerfile, and workflow lints, keep-going
[group("lint")]
lint-all: _js
    JS_READY=1 dev/run-checks --serial {{ lint_full }}

# Apply the fast automatic lint fixes: clippy, then oxlint; stage your changes first
[group("lint")]
lint-fix: lint-fix-rs lint-fix-ts

# Clippy over all targets; reports the warnings of every crate, then fails if there were any
[group("lint")]
lint-rs *args:
    {{ lint_env }} CARGO_BUILD_WARNINGS=deny cargo clippy --locked --workspace --all-targets --keep-going "$@"

# Clippy over the WebAssembly back end for the WebAssembly target; reports the warnings of every crate, then fails if there were any
[group("lint")]
lint-wasm *args:
    {{ lint_env }} CARGO_BUILD_WARNINGS=deny cargo clippy --locked --config=dev/cargo/wasm-st.toml -p app-wasm --bins --target=wasm32-unknown-emscripten --keep-going "$@"

# Clippy over the threaded WebAssembly back end, which compiles the code gated on `target_feature = "atomics"`; reports the warnings of every crate, then fails if there were any
[group("lint")]
lint-wasm-mt *args:
    CARGO_TARGET_DIR={{ quote(lint_target_dir / "wasm-mt") }} {{ wasm_mt_lint_kache_env }} CARGO_BUILD_WARNINGS=deny cargo +{{ wasm_threads_toolchain }} clippy --locked {{ wasm_mt_config }} -p app-wasm --bins --target=wasm32-unknown-emscripten --keep-going "$@"

# Apply clippy's machine-applicable fixes; stage your changes first
[group("lint")]
lint-fix-rs:
    {{ lint_env }} cargo clippy --locked --workspace --all-targets --fix --allow-staged

# TypeScript lints (oxlint, type-aware) and the React 19 pin, keep-going
[group("lint")]
[script]
lint-ts: _js
    status=0
    bun run --silent lint || status=1
    jq -e '.workspaces.catalog.react | startswith("19.")' package.json >/dev/null || { printf 'the react catalog entry must stay on 19.x: %s\n' {{ quote(react_pin_reason) }} >&2; status=1; }
    exit "${status}"

# Apply oxlint's automatic fixes
[group("lint")]
lint-fix-ts: _js
    bun run --silent lint:fix

# Lint libraries (dylint) gated against .config/mordant-baseline.toml, then the unused public items they recorded; reports every finding, then fails if there were any
[group("lint")]
[script]
dylint *args:
    status=0
    rm -f {{ quote(dylint_over_baseline) }}
    DYLINT_RUSTFLAGS={{ quote(dylint_rustflags) }} CARGO_BUILD_WARNINGS=deny {{ dylint_cmd }} -- {{ dylint_cargo_args }} --keep-going "$@" || status=1
    if [[ -s {{ quote(dylint_over_baseline) }} ]]; then printf 'mordant: findings over the committed baseline:\n' >&2; cat {{ quote(dylint_over_baseline) }} >&2; status=1; fi
    (cd dev/lints/dylint-custom && {{ uncached_env }} {{ pub_unused_env }} cargo run --quiet --release --locked --target-dir {{ quote(dylint_target_dir / "report") }} --bin pub-unused-report -- {{ quote(justfile_directory() / "Cargo.toml") }} {{ prepend("--exclude-crate ", public_api_crates) }}) || status=1
    exit "${status}"

# Apply the automatic fixes of the lint libraries (dylint); stage your changes first
[group("lint")]
dylint-fix:
    rm -f {{ quote(dylint_over_baseline) }}
    DYLINT_RUSTFLAGS={{ quote(dylint_rustflags) }} {{ dylint_cmd }} --fix -- --allow-staged {{ dylint_cargo_args }}

# Accept the current mordant findings: rewrites .config/mordant-baseline.toml, commit it afterwards
[confirm("Rewrite .config/mordant-baseline.toml with the current findings?")]
[group("lint")]
dylint-baseline:
    DYLINT_RUSTFLAGS={{ quote(dylint_rustflags) }} MORDANT_BASELINE_WRITE=1 {{ dylint_cmd }} -- {{ dylint_cargo_args }} --keep-going

# Clippy over the lint libraries in dev/lints, in each library's workspace and pinned nightly; reports the warnings of every library, then fails if there were any
[group("lint")]
[script]
lint-dev-rs *args:
    status=0
    for dir in dev/lints/dylint-*/; do (cd "${dir}" && {{ uncached_env }} CARGO_TARGET_DIR={{ quote(dev_lints_target_dir / "lint") }} CARGO_BUILD_WARNINGS=deny cargo clippy --locked --workspace --all-targets --keep-going "$@") || status=1; done
    exit "${status}"

# Type checks (bun check) and lints (oxlint) of the oxlint plugins in dev/lints, keep-going
[group("lint")]
[script]
lint-dev-ts: _js
    status=0
    for project in dev/lints/oxlint dev/lints/oxlint-anti-slop; do bun check --all -p "${project}" || status=1; done
    bun --bun oxlint dev/lints || status=1
    exit "${status}"

# Unnecessary public surface (cargo-hawk), denying warnings
[group("lint")]
hawk *args:
    {{ uncached_env }} cargo +{{ hawk_toolchain }} hawk check --config .config/hawk.toml --target-dir {{ quote(hawk_target_dir) }} {{ prepend("--exclude-crate=", public_api_crates) }} -W warnings "$@"

# Dependency bans, licenses, and sources (cargo-deny, offline)
[group("lint")]
deny:
    cargo deny --locked --all-features --config .config/deny.toml check bans licenses sources

# Unused Rust dependencies (cargo-shear)
[group("lint")]
shear:
    cargo shear

# TypeScript type checks of every project that tsconfig.json references (bun check), and the TypeScript version of bun check against the typescript catalog entry that editors run, keep-going
[group("lint")]
[script]
typecheck: _js
    status=0
    bun check -b --all || status=1
    ts_bun="$(bun -p process.versions.typescript)"
    ts_editor="$(jq -r '.workspaces.catalog.typescript' package.json)"
    [[ "${ts_bun}" == "${ts_editor}" ]] || { printf 'bun check runs TypeScript %s, but the typescript catalog entry that editors run is %s: pin both to the same version\n' "${ts_bun}" "${ts_editor}" >&2; status=1; }
    exit "${status}"

# Unused TypeScript files, exports, and dependencies (knip), keep-going
[group("lint")]
[script]
knip: _js
    status=0
    bun run --silent knip || status=1
    bun run --silent knip:production || status=1
    exit "${status}"

# Shell scripts in dev/ (shellcheck)
[group("lint")]
lint-shell:
    dev/shell-files | xargs -0r shellcheck --source-path=SCRIPTDIR

# Dockerfiles (hadolint)
[group("lint")]
lint-docker:
    hadolint --config .config/hadolint.yaml {{ dockerfiles }}

# GitHub Actions workflows (actionlint)
[group("lint")]
lint-workflows:
    actionlint

# Format Rust, TypeScript, shell, TOML, and the justfile
[group("format")]
fmt: fmt-rs fmt-ts fmt-other

# Check formatting of Rust, TypeScript, shell, TOML, and the justfile, keep-going
[group("format")]
fmt-check: _js
    JS_READY=1 dev/run-checks --serial fmt-check-rs fmt-check-ts fmt-check-other

# Format Rust (rustfmt)
[group("format")]
fmt-rs:
    cargo fmt --all

# Check formatting of Rust (rustfmt)
[group("format")]
fmt-check-rs:
    cargo fmt --all --check

# Format TypeScript, JavaScript, JSON, YAML, and CSS (oxfmt)
[group("format")]
fmt-ts: _js
    bun run --silent format

# Check formatting of TypeScript, JavaScript, JSON, YAML, and CSS (oxfmt)
[group("format")]
fmt-check-ts: _js
    bun run --silent format:check

# Format shell scripts (shfmt), TOML (taplo), and the justfile
[group("format")]
fmt-other:
    dev/shell-files | xargs -0r shfmt --write
    dev/toml-files | RUST_LOG=warn xargs -0r taplo fmt
    just --fmt

# Check formatting of shell scripts (shfmt), TOML (taplo), and the justfile, keep-going
[group("format")]
[script]
fmt-check-other:
    status=0
    dev/shell-files | xargs -0r shfmt --diff || status=1
    dev/toml-files | RUST_LOG=warn xargs -0r taplo fmt --check --diff || status=1
    just --fmt --check || status=1
    exit "${status}"

# Regenerate the committed generated files: just gen [schemas|openapi|catalog|ts-client|napi-types|wasm-types|cli-docs|data-index|i18n|design]...
[group("generated")]
gen *groups: _js
    dev/generated generate "$@"

# Fail when a committed generated file differs from a fresh generation
[group("generated")]
generated-check: _js
    dev/generated check

# Write the index of the example data, data/index.json, from the files git tracks in data/: just data-reindex [--output <file>]
[group("generated")]
data-reindex *args:
    dev/data-reindex "$@"

# Download Natural Earth 5.1.2 and the Noto Sans glyphs, check their SHA-256, and write the basemap of the Auspice map (uses the network)
[group("generated")]
basemap: _js
    bun packages/app-ui/build/basemap.ts

# Fail when a reference fixture is missing, stale, or unclaimed in dev/registry/reference-files.toml
[group("generated")]
fixtures-check:
    dev/fixtures-check

# Fail when the prebuilt liblzma or libzstd of .config/mise.toml or .config/mise.image.toml differs from the C version that liblzma-sys or zstd-sys bundles, or when their entries name different releases of a library
[group("generated")]
prebuilt-libs-check:
    dev/prebuilt-libs-check

# Start the web and API dev servers in the foreground until Ctrl-C
[group("app")]
up: _js
    dev/app up

# Build the web app and the API server for production and serve both from one port until Ctrl-C
[group("app")]
serve: _js
    dev/app serve

# Probe the dev servers; exits non-zero when one is absent or built from another commit
[group("app")]
health:
    dev/app health

# Resolved ports and URLs of this checkout, and what each dev server was built from
[group("app")]
status:
    dev/app status

# Start the web2 dev server, the web app on the WebAssembly back end in a web worker, in the foreground until Ctrl-C; after a Rust change run `just build-wasm` and `just build-wasm-mt` again
[group("app")]
up-web2: _js (build-wasm "dev") (build-wasm-mt "dev")
    dev/app up-web2

# Build the web2 app for production (WebAssembly back end of the dist profile) and serve it until Ctrl-C
[group("app")]
serve-web2: _js (build-wasm "prod") (build-wasm-mt "prod")
    dev/app serve-web2

# Start the docs site dev server for writing pages, which reloads them as they change, in the foreground until Ctrl-C; search and the version list work only in `just docs-prod`
[group("app")]
docs: _js
    dev/app docs

# Build the docs site as published and serve the build like the docs host (site root at /, the build at /dev), in the foreground until Ctrl-C
[group("app")]
docs-prod: _js
    dev/app docs-prod

# List the docs translations to write: missing, stale (the English page changed), or orphan (no English page), each with the `sourceHash` of its English page
[group("app")]
docs-i18n-status: _js
    bun packages/app-docs/src/translations/status.ts

# Start the desktop app in development mode, with the Node addon of the dev profile (in the container: TREETIME_DOCKER_X11=1)
[group("app")]
desktop: _js (build-napi "dev")
    dev/app desktop

# Build the desktop app for production (Node addon of the dist profile) and start it from the checkout (in the container: TREETIME_DOCKER_X11=1)
[group("app")]
desktop-prod: build-desktop
    TREETIME_PROJECT_ROOT="${PWD}" node packages/app-desktop/node_modules/electron/cli.js packages/app-desktop --enable-logging

# Production build of the web app
[group("app")]
build-web: _js
    bun run --silent build:web

# Production build of the web2 app, with the WebAssembly back end of the dist profile; both modules compile at the same time
[group("app")]
build-web2: _js (_compile-wasm-modules "prod") (build-wasm "prod") (build-wasm-mt "prod")
    bun run --silent build:web2

# Build of the docs site into packages/app-docs/dist, with the site root files in packages/app-docs/dist-root
[group("app")]
build-docs: _js
    bun run --silent build:docs

# Production build of the desktop app, with the Node addon of the dist profile
[group("app")]
build-desktop: _js (build-napi "dist")
    bun run --silent build:desktop

# Package the desktop app into .out/treetime-desktop-<target>.<ext>: just package-desktop [x86_64-unknown-linux-gnu|x86_64-pc-windows-gnullvm|...]; other targets need the addon from `just cross-napi`
[group("app")]
package-desktop target="x86_64-unknown-linux-gnu": _js
    if [[ {{ quote(target) }} == "x86_64-unknown-linux-gnu" ]]; then just build-napi dist && mkdir -p .out && cp packages/app-napi/app-napi.node .out/app-napi-x86_64-unknown-linux-gnu.node; fi
    bun run --silent build:desktop
    dev/desktop/package {{ quote(target) }}

# Run all benchmarks (bench profile: the shipped dist settings)
[group("bench")]
bench *args:
    source dev/lib/dist-flags.sh && export_dist_flags binary && cargo bench --locked --workspace --benches "$@"

# Sample a profile of a binary (host only, needs Docker and perf or samply): just profile treetime -- <args>
[group("bench")]
profile *args:
    dev/profile "$@"

# Explain why a crate is in the dependency tree: just why <crate> [cargo tree options]
[group("deps")]
why crate *args:
    cargo tree --locked --invert "$@"

# Update Cargo.lock within the manifest ranges to releases at least 7 days old; after adding a dependency: just deps-update --workspace
[confirm("Update Cargo.lock?")]
[group("deps")]
deps-update *args:
    {{ cargo_min_age }} update "$@"
    just deps-age
    just kache-input-audit

# Upgrade the Rust dependency pins to the newest releases at least 7 days old (main checkout only)
[confirm("Upgrade the Rust dependency pins and rewrite Cargo.lock?")]
[group("deps")]
deps-upgrade *args: _main-checkout
    cargo upgrade --pinned --incompatible --recursive "$@"
    {{ cargo_min_age }} update
    just deps-age
    just kache-input-audit

# Upgrade the named JavaScript packages to their newest releases at least 7 days old (main checkout only)
[group("deps")]
deps-upgrade-ts +packages: _main-checkout
    source dev/lib/env.sh && with_bun_cache_lock bun update --latest "$@"

# Audit the build scripts and proc macros, in the workspace and the dependencies, for inputs that kache cannot see, and record the result with the sha256 of Cargo.lock in dev/kache-input-audit.toml (network: fetches missing crates)
[group("deps")]
kache-input-audit *args:
    dev/kache-input-audit "$@"

# Fail when dev/kache-input-audit.toml does not match Cargo.lock, the manifests, the tool pins, or the Cargo and kache configuration, or a finding has no review; the fix is just kache-input-audit and a review of each new finding
[group("deps")]
kache-input-audit-check:
    dev/kache-input-audit --check >/dev/null

# Fail when a crate in Cargo.lock was published less than 7 days ago (network)
[group("deps")]
deps-age:
    dev/crate-age Cargo.lock dev/lints/*/Cargo.lock

# Security advisories of both dependency graphs and the crate publish age (network), keep-going
[group("deps")]
audit: _js
    JS_READY=1 dev/run-checks --serial audit-rs audit-ts deps-age

# Security advisories of the Rust dependencies (cargo-deny, network)
[group("deps")]
audit-rs:
    cargo deny --locked --all-features --config .config/deny.toml check advisories

# Security advisories of the JavaScript dependencies (bun audit, network)
[group("deps")]
audit-ts: _js
    bun audit

# Newer releases of the tools pinned in .config/mise.toml
[group("deps")]
tools-outdated:
    mise outdated --bump

# Lock .config/mise.lock for every supported host platform after a change to .config/mise.toml; name the changed tools to lock only those
[group("deps")]
tools-lock *tools:
    mise lock --platform linux-x64,linux-arm64,macos-x64,macos-arm64 "$@"

# Lock .config/mise.image.lock for the platform of the Docker images after a change to .config/mise.image.toml; name the changed tools to lock only those
[group("deps")]
[script]
tools-lock-image *tools:
    if [[ $# -eq 0 ]]; then
      names="$(yq -p toml -o yaml '.tools | keys | .[]' .config/mise.image.toml)"
      if [[ -z "${names}" ]]; then
        printf 'No tools found in .config/mise.image.toml\n' >&2
        exit 1
      fi
      readarray -t tools <<<"${names}"
      set -- "${tools[@]}"
    fi
    # One tool per call: given many tools at once, mise 2026.10 leaves some new
    # entries unlocked without an error.
    for tool in "$@"; do
      MISE_ENV=image mise lock --platform linux-x64 "${tool}"
    done

# Install the JavaScript dependencies from bun.lock. Bun copies the packages into
# node_modules (copyfile), because its default on Linux links them to the files
# of the cache, which other worktrees and projects share, so a patched package
# in one worktree would change the cache for all.
_js:
    [[ -n "${JS_READY:-}" ]] || { source dev/lib/env.sh && with_bun_cache_lock bun install --frozen-lockfile --silent && just _astro-sync; }

# Generate the content collection types of the docs site (packages/app-docs/.astro), which the type check and the type-aware lint read
_astro-sync:
    bun run --silent --cwd packages/app-docs sync >/dev/null

# Compile both WebAssembly modules at the same time. They use their own target
# folders and toolchains, and the last step of each, the fat LTO of the dist
# profile, runs on one CPU, so the two builds overlap instead of leaving CPUs
# idle. A recipe runs once per `just` call, so build-wasm and build-wasm-mt
# after this one only copy the modules.
[parallel]
_compile-wasm-modules mode: (_compile-wasm mode) (_compile-wasm-mt mode)

# Compile the single-threaded WebAssembly module: just _compile-wasm [dev|release|prod]
_compile-wasm mode:
    cargo build --locked --config=dev/cargo/wasm-st.toml --profile={{ if mode == "prod" { "dist" } else { quote(mode) } }} --target=wasm32-unknown-emscripten -p app-wasm

# Compile the threaded WebAssembly module: just _compile-wasm-mt [dev|release|prod]
_compile-wasm-mt mode:
    CARGO_TARGET_DIR={{ quote(wasm_mt_target_dir) }} {{ wasm_mt_kache_env }} cargo +{{ wasm_threads_toolchain }} build --locked {{ wasm_mt_config }} --profile={{ if mode == "prod" { "dist" } else { quote(mode) } }} --target=wasm32-unknown-emscripten -p app-wasm

_main-checkout:
    test "$(git rev-parse --path-format=absolute --git-common-dir)" = "$(git rev-parse --path-format=absolute --git-dir)" || { printf 'run this recipe in the main checkout, not in a worktree\n' >&2; exit 1; }
