# Pipeline coalescent references resolve when the step writes no coalescent output

A `pipeline` step can pass an output of an earlier step with `{{ steps.<name>.outputs.<selection> }}` (`fn resolve_selection_path` in [packages/app-cli/src/cli/pipeline/resolve.rs](../../packages/app-cli/src/cli/pipeline/resolve.rs)). The reference resolves to every path that the output plan of the producer holds, also when the producer writes no file at that path.

A `timetree` step without `coalescent` writes no coalescent output. Its plan still holds `timetree.coalescent.tsv` and `timetree.coalescent.json` when the step lists `coalescent`, `coalescent-json` or `all` in `output_selection`:

- `fn plan` in [packages/app-output/src/output_plan.rs](../../packages/app-output/src/output_plan.rs) rejects only the outputs that the settings rule out (`fn ensure_not_ruled_out`), and `fn all_selectable` in [packages/app-output/src/command_outputs.rs#L18-L25](../../packages/app-output/src/command_outputs.rs#L18-L25) keeps both coalescent outputs, because `OutputSettings::unavailable` in [packages/app-output/src/output_conditions.rs](../../packages/app-output/src/output_conditions.rs) has no entry for them
- The run skips the files with a debug message ("no coalescent prior was set (use --coalescent)", `fn write_model_outputs` in [packages/app-commands/src/commands/timetree/run.rs#L231-L249](../../packages/app-commands/src/commands/timetree/run.rs#L231-L249))

A later step that reads `{{ steps.tt.outputs.coalescent }}` then reads a file that an earlier run left at that path, without a message, or fails late when no file exists. `pipeline --dry-run` lists the files as planned. No command reads a coalescent table as input, so the stale read needs a step that passes the path to another input.

The model output had the same defect. The rule that a run fits no model (`ModelOutputs` in `OutputSettings`) leaves the model out of the plan when the step lists it in `output_selection`, and a pipeline reference to it stops before any step runs with a message that names the setting. The translation output is not affected: its default name holds the `{cds}` placeholder, which a reference rejects as a per-CDS template, and a step that names `output_translations` without `translations` fails before the next step runs.

> [!IMPORTANT]
> **Investigation required.** The stale read follows from the code above and is not reproduced. Reproduce it with a two-step pipeline: a `timetree` step without `coalescent` and with `output_selection: [coalescent]`, and a second step that reads `{{ steps.tt.outputs.coalescent }}`, with a file left at `<output_all>/tt/timetree.coalescent.tsv`.

## Fix direction

Give `OutputSettings` the knowledge whether the run has a coalescent prior, as it knows whether the run fits a model, and leave the coalescent outputs out of the plan of a run without one. A pipeline reference to them then fails at resolution with the reason that `fn resolve_selection_path` reads from `OutputSettings::unavailable`.

## Validation

- A pipeline whose second step reads `{{ steps.tt.outputs.coalescent }}` of a `timetree` step without `coalescent` stops before any step runs, with a message that names `--coalescent`
- `timetree --output-selection coalescent` without `--coalescent` still exits 0 and writes no coalescent file, as `--output-selection` documents for outputs without data
