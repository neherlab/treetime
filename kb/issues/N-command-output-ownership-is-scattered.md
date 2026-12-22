# Command output ownership is scattered

The shared output module owns selection, default sets, path resolution, and tree-format dispatch through `fn plan()` [`packages/app-output/src/output_plan.rs#L22`](../../packages/app-output/src/output_plan.rs#L22) and `fn write_run_tree_outputs()` [`packages/app-output/src/tree_output.rs#L23`](../../packages/app-output/src/tree_output.rs#L23). Command runners with non-tree outputs still registers non-tree fields, checks data prerequisites, calls `output_unavailable()` [`packages/app-output/src/output_plan.rs#L503`](../../packages/app-output/src/output_plan.rs#L503) when data is missing, chooses projection inputs and comment providers, and writes non-tree outputs independently.

`OutputRequest::resolve()` [`packages/app-commands/src/commands/shared/output_args.rs#L331`](../../packages/app-commands/src/commands/shared/output_args.rs#L331) is pure, and tree projection and writing are centralized. Ownership of a complete output plan and materialization contract remains distributed across command modules.

## Impact

Adding an output kind or changing its data prerequisites requires inspecting the selection registry, command capability/default sets, one or more command runners, and format-specific writers.

Each such runner supplies another keyed slice of non-tree fields and chooses when required domain facts are available. Tree output is centralized, but non-tree output still requires command-specific checks and dispatch. The effective output contract is therefore the intersection of registry declarations and runner control flow.

## Design question

Define whether output descriptors own command capability and data prerequisites, and whether analysis results expose renderable in-memory views that a shared materializer consumes. Filesystem adapters must remain separable from pure planning and projection tests.

## Required properties

- One descriptor states selection name, extension, command availability, default status, and required domain facts.
- Resolution produces a pure complete plan without creating directories or files.
- Materialization receives analysis facts and chooses projection and writer behavior in one boundary.
- In-memory projections remain testable without filesystem I/O.
- Missing prerequisites fail before partial output is written.

> [!IMPORTANT]
> **Decision required.** When a run fails late, should it keep the output files that it already finished? One option writes each output file as soon as its data is ready, so users can salvage part of the results. The other keeps the outputs of a run transactional, as the validation below assumes, so a failed run leaves no partial result. `timetree` opens the FASTA writers before inference ([packages/app-commands/src/commands/timetree/run.rs#L144-L147](../../packages/app-commands/src/commands/timetree/run.rs#L144-L147)), so a failure before the first sequence can leave an empty `timetree.sequences.fasta`.

## Validation

- Registry tests prove every selection has one complete descriptor and every command default is supported.
- Planning tests cover explicit paths, output directories, compression, conflicts, and unavailable outputs without touching the filesystem.
- Materialization tests cover each output kind from typed analysis results.
- Integration tests verify transactional behavior when one selected writer fails.

## Related issues

- [N-core-command-module-shared-ops-entanglement.md](N-core-command-module-shared-ops-entanglement.md)
