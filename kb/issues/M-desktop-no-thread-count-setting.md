# The desktop app has no thread-count setting

The CLI takes `-j` and the web app a `jobs` URL parameter, but the desktop app has no thread setting: `jobs_args` is ignored in the command arguments of the N-API back end, and no thread pool is set per job, so every run uses the global Rayon pool with one thread per logical CPU. The tree-building libraries take the thread count of that pool (`fn build_with_library()` in `packages/treetime/src/build/library.rs`, `rayon::current_num_threads()`).

## Impact

A desktop user cannot leave cores free for other work during a long build or analysis, while the request for in-process tree building asked for a thread count on every surface.

## Fix direction

Add a jobs setting to the desktop app with the same default as the CLI, and run each job in a Rayon pool of that size, which the libraries then follow.
