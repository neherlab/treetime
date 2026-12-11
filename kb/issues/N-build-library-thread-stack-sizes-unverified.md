# Stack sizes of the library threads are not verified

The native library calls run on a dedicated thread with a 64 MiB stack (`THREAD_STACK_BYTES` in `packages/treetime-phylo-sys/src/worker.rs`). The OpenMP worker threads of the libraries keep the default stack of the platform (512 KiB on macOS, 1 MiB on Windows, 8 MiB on Linux). In the threaded web module, the library runs on the thread of the run with the default stack of that thread, and its OpenMP threads run on Emscripten pthreads with Emscripten's default stack.

> [!IMPORTANT]
> **Investigation required.** Run each library on a deep ladder tree (thousands of samples in a caterpillar topology) on macOS, Windows, and in both web modules, and check for stack overflows in recursive traversals; set the OpenMP stack size (`OMP_STACKSIZE` or `kmp_set_stacksize_s`) and the web thread stacks when they overflow.
