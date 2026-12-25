# Pipeline model references resolve when the step fits no substitution model

A `pipeline` step can read the model of an earlier step with `model_file: "{{ steps.fit.outputs.model }}"`. With `output_all` on step `fit`, the planned outputs list the default model path (`ancestral.model.json`) for every run (`fn outputs` of `CommandKind` in [packages/app-output/src/command_outputs.rs](../../packages/app-output/src/command_outputs.rs), `fn resolve_selection_path` in [packages/app-cli/src/cli/pipeline/resolve.rs](../../packages/app-cli/src/cli/pipeline/resolve.rs)). Two runs fit no model and skip the file with a warning (`fn write_gtr_output` in [packages/app-commands/src/commands/shared/gtr_output.rs](../../packages/app-commands/src/commands/shared/gtr_output.rs)):

- `ancestral` with `method_anc: parsimony`
- `timetree` with a sequence length and no alignment

The next step then reads a model left at that path by an earlier run, or fails late when no file exists. `OutputSettings` in [packages/app-output/src/output_conditions.rs](../../packages/app-output/src/output_conditions.rs) marks unavailable sequence and inferred-tree outputs, but has no entry for the model.

> [!IMPORTANT]
> **Decision required.** An entry `NotReconstructed` for the model makes the pipeline reject the reference with a message that names `method_anc` or `alignment`. Through `fn ensure_available` it also turns an explicit `--output-model` with these settings from a warning into an argument error, which is new behavior that people meet. The other option keeps the explicit request a warning and marks the model a conditional output (`OutputCondition`), which the pipeline already rejects in references.
