# The output vocabulary is spelled out in five places

Every output is listed separately in these places, and adding one output means editing every list that applies to it:

- `enum OutputSelection` and its `facts()` table, whose `flag_name` column restates the clap flag names ([packages/app-output/src/output_plan.rs](../../packages/app-output/src/output_plan.rs))
- `fn CommandKind::outputs()`, the per-command table of outputs and default rules ([packages/app-output/src/command_outputs.rs](../../packages/app-output/src/command_outputs.rs))
- The per-command selection enums that `command_outputs!` makes ([packages/app-commands/src/commands/shared/output_args.rs](../../packages/app-commands/src/commands/shared/output_args.rs))
- The per-file flag fields: `struct OutputCoreArgs` for the tree outputs in the same file, the other outputs in the `args.rs` of each command, and the conversions of these fields to selections (`struct TreeOutputPaths`)
- `fn output_table()`, the outputs of each web command that the result views read, required or optional ([packages/app-wasm/src/output_table.rs](../../packages/app-wasm/src/output_table.rs))

No test checks the lists against each other, and each list is written by hand, except that `packages/app-wasm/src/__tests__/test_output_table.rs` checks that `output_table()` names only outputs that the command writes.

Remaining work: one table with one row per output (name, file extension, CLI flag, description, commands, default status) that every list derives from, so that the per-command enums and per-file flags are generated instead of checked.
