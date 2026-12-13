# A library callback that writes a line to a C++ standard stream deadlocks the call

Every archive of `binarylandia/build_phylo` (CMAPLE, IQ-TREE, FastTree, RAxML-NG, RAxML 8, and VeryFastTree) shares the shim `shim/common/tt_shim.hpp`. During a call, the shim redirects `std::cout`, `std::cerr`, and `std::clog` to the log callback (`StreamCapture` at `#L339`, created for every call at `#L447`). A callback that writes a whole line to one of these streams blocks its own thread, and the call never returns. Line numbers refer to `build_phylo` `db2b92a`.

## Mechanism

- `Call::log()` (`#L210-L215`) holds the non-recursive `Call::mutex_` while it runs the log callback. `Call::checkpoint()` (`#L219-L233`) holds the same mutex while it runs the progress and the cancel callbacks
- A callback that writes a line to a redirected stream enters `LogLineBuffer::xsputn()` (`#L291-L308`), which sends the complete line through `emit()` (`#L313-L324`) to `Call::log()` on the same thread
- `Call::log()` then waits for `Call::mutex_`, which the same thread already holds

A write without a line end stays in the buffer of the stream and does not block at once.

## Evidence

The x86_64 Linux assets `cmaple-static-2.0.0`, `iqtree-static-3.1.4`, and `fasttree-static-2.2.0` of the published release `phylo-1-2026-12-10_16-59-31`, each called once with 8 sequences, 1 thread, and a log callback that writes `std::cerr << line << std::endl`, hang without CPU use (`futex_wait`) until `timeout 30` ends them (exit 124). The same calls with a callback that writes with `fprintf(stderr, ...)` return status 0. The RAxML-NG, RAxML 8, and VeryFastTree archives use the same shim; they were not probed.

## Scope

TreeTime does not meet the deadlock: its callbacks (`fn log_line()`, `fn report_progress()`, `fn is_cancelled()` in `packages/treetime-phylo-sys/src/call.rs`) are Rust and write to no C++ stream. A C or C++ consumer of the archives meets it, and so would TreeTime if a callback came to call C++ code that writes to these streams.

This is a different failure from [N-build-library-callbacks-abort-on-panic.md](N-build-library-callbacks-abort-on-panic.md): a Rust panic that reaches the `extern "C"` boundary aborts the process, while this deadlock leaves the process hung, and no panic is involved.

## Fix direction

In `build_phylo`, run the callbacks without `Call::mutex_` held and serialize them in another way, or send a line that a callback writes during a callback to the original stream buffer (a per-thread reentry guard). If the shim keeps the lock, state in `include/tt_build.h` that a callback must not write to the C++ standard streams. The shim of the published CMAPLE, IQ-TREE, and FastTree archives cannot change, so a fix reaches them only with the next new release ([N-build-deferred-archive-fixes-and-header-split.md](N-build-deferred-archive-fixes-and-header-split.md)).
