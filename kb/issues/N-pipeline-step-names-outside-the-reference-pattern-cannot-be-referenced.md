# Pipeline step names with other characters than letters, digits, underscores and hyphens cannot be referenced

A `pipeline` step takes any string as its `name` (`fn RawStep::from_value` in [packages/app-cli/src/cli/pipeline/types.rs#L109-L113](../../packages/app-cli/src/cli/pipeline/types.rs#L109-L113)), and the schema of the pipeline file accepts any string (`packages/schemas/input-config-pipeline.schema.json`). A reference to an earlier step matches the step name with `[A-Za-z0-9_\-]+` (`fn step_ref` in [packages/app-cli/src/cli/pipeline/resolve.rs#L209-L213](../../packages/app-cli/src/cli/pipeline/resolve.rs#L209-L213)).

A step named `fit tree`, `fit.tree` or `fit/tree` therefore passes the plan, and `{{ steps.fit tree.outputs.nwk }}` is not read as a step reference: the text goes to the template interpolation, which does not know the step outputs. The message of that failure names no step reference. Before the hyphen joined the pattern, `{{ steps.opt-a.outputs.nwk }}` failed this way with `unknown namespace 'a'`.

The name also names the output folder of the step under `output_all` (`dir.join(&raw.name)` in `fn resolve_pipeline`, [packages/app-cli/src/cli/pipeline/resolve.rs#L59](../../packages/app-cli/src/cli/pipeline/resolve.rs#L59)), so a name with `/` or `..` places the outputs of the step in another folder.

> [!IMPORTANT]
> **Investigation required.** The messages of the template interpolation for names with a space, a dot or a slash are not recorded. Collect them with a two-step pipeline whose second step references the first one by such a name.

## Fix direction

Check the step name where the pipeline file is read, with the character set of `fn step_ref`, and stop with a message that names the step and the allowed characters. Use one definition of the character set for the check and the reference pattern, and give the schema the same `pattern`, so that an editor marks the name too.

## Validation

- A step named `fit tree` stops when the pipeline file is read, with a message that names the step and the allowed characters
- A step named `fit-tree_2` still resolves `{{ steps.fit-tree_2.outputs.nwk }}`
