# A panic in a library callback aborts the process

The log, progress, and cancel callbacks that the tree-building libraries call are `extern "C"` functions (`fn log_line()`, `fn report_progress()`, `fn is_cancelled()` in `packages/treetime-phylo-sys/src/call.rs`) without `std::panic::catch_unwind`. A panic inside one of them, for example in a log sink, cannot unwind through the C++ frames, and Rust aborts the whole process: the desktop back end or the CLI ends without an error message.

## Fix direction

Catch a panic in each callback, record it, ask the library to stop through the cancel callback, and return the recorded panic as the error of the build.
