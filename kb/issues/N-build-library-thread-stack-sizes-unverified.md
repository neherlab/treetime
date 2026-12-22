# Stack sizes of the library threads are not verified

The native library calls run on a dedicated thread with a 64 MiB stack (`THREAD_STACK_BYTES` in `packages/treetime-phylo-sys/src/worker.rs`). The OpenMP worker threads (`cmaple`, `iqtree`, `fasttree`, `veryfasttree`) get the default of LLVM's libomp, 4 MiB on x86_64 and 1 MiB on arm64 (`KMP_DEFAULT_STKSIZE` in `openmp/runtime/src/kmp.h` of LLVM 22.1.0). RAxML-NG's `std::thread` workers keep the default stack of the platform. RAxML 8's `pthreads` archive sets an explicit worker stack size of 8 MiB on native targets and 2 MiB on WebAssembly (`patches/raxml8/0007-library-threads.patch` of `build_phylo`), which has not been measured on deep trees ([N-build-raxml-veryfasttree-archive-checks-deferred.md](N-build-raxml-veryfasttree-archive-checks-deferred.md)).

In the web modules:

- The single-threaded module runs the library on the main stack of the module, which `-sSTACK_SIZE=8MB` sets for the `wasm32-unknown-emscripten` target in `.cargo/config.toml`
- The threaded module runs the job on the run thread, a `std::thread` that `Job::run` in `packages/app-wasm/src/job.rs` starts without a stack size, so the library runs with the default stack of a Rust thread, and its OpenMP (`mt-omp`) or `pthreads` (`mt-pthreads`) worker threads run on Emscripten pthreads with Emscripten's default stack (2 MiB for RAxML 8)

> [!IMPORTANT]
> **Investigation required.** Run each library on a deep ladder tree (thousands of samples in a caterpillar topology) on Linux with musl, macOS, Windows, and in both web modules, measure the worker stack sizes, and check for stack overflows in recursive traversals; set the OpenMP stack size (`OMP_STACKSIZE` or `kmp_set_stacksize_s`), the `pthreads` worker stacks, the stack of the run thread, and the web thread stacks when they overflow.
