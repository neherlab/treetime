# The output vocabulary is spelled out in six places

Every output is listed separately in these places, and adding one output means editing every list that applies to it:

- `enum OutputSelection` and its `facts()` table, whose `flag_name` column restates the clap flag names ([packages/app-output/src/output_plan.rs](../../packages/app-output/src/output_plan.rs))
- `fn CommandKind::outputs()`, the per-command table of outputs and default rules ([packages/app-output/src/command_outputs.rs](../../packages/app-output/src/command_outputs.rs))
- The per-command selection enums that `command_outputs!` makes ([packages/app-commands/src/commands/shared/output_args.rs](../../packages/app-commands/src/commands/shared/output_args.rs))
- The per-file flag fields: `struct OutputCoreArgs` for the tree outputs in the same file, the other outputs in the `args.rs` of each command, and the conversions of these fields to selections (`struct TreeOutputPaths`)
- `fn result_outputs()`, the outputs that the app reads ([packages/app-backend/src/results/outputs.rs](../../packages/app-backend/src/results/outputs.rs))
- The `impl_run_config!` lists, the outputs that an app run always writes ([packages/app-backend/src/command.rs](../../packages/app-backend/src/command.rs))

The test `packages/app-cli/src/__tests__/test_cli_output_lists.rs` checks the lists against each other: the `--output-selection` values and the per-file flags of each command against `CommandKind::outputs()` and the flag names of `facts()`, the default set of each command, and that `result_outputs()` names only outputs that the command writes. A list that drifts fails the test, but each list is still written by hand.

Remaining work: one table with one row per output (name, file extension, CLI flag, description, commands, default status) that every list derives from, so that the per-command enums and per-file flags are generated instead of checked.
