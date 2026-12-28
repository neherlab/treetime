# IQ-TREE prints 1487 syscall warnings in the web app

A `build` with `tree_builder: iqtree` on `data/flu/h3n2/20` in the single-threaded WebAssembly module writes `warning: unsupported syscall: __syscall_getrusage` 1487 times to standard error. In the browser, standard error of a run worker is its console, so the console fills with these lines during every IQ-TREE build. `native-nj` and `timetree` print none.

## Evidence

- Measured on tree `f66b9f8d` with the parity driver of the check of the web app against the CLI: `bun <driver>.ts --only flu20-build-iqtree 2>&1 | grep -c unsupported.syscall` gives 1487

> [!IMPORTANT]
> **Investigation required.** Confirm that the line comes from the `getrusage` stub of Emscripten, find the calls of `getrusage` in the IQ-TREE sources of `binarylandia/build_phylo` and check whether the threaded module and the other library methods print the same line.

## Fix direction

In the IQ-TREE archives for `wasm32-unknown-emscripten`, measure CPU time without `getrusage` (for example with `clock()` or the wall clock that Emscripten supports), so the module prints no warning per call.

## Validation

- An IQ-TREE `build` on `data/flu/h3n2/20` in both modules writes no `unsupported syscall` line to standard error
