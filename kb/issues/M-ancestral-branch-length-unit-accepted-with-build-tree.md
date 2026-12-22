# Ancestral accepts `--branch-length-unit years` for a tree that it builds

`--branch-length-unit` names the unit of the input tree ([packages/app-commands/src/commands/ancestral/model_file.rs#L82-L96](../../packages/app-commands/src/commands/ancestral/model_file.rs#L82-L96)). With `--build-tree`, `ancestral` builds the tree from the alignment, so its branch lengths are in substitutions per site, but the command accepts `years` for that tree and uses it:

- **With `--model-file`**: the built tree goes through `fn reconstruction_branch_lengths()` like an input tree ([packages/app-commands/src/commands/ancestral/run.rs#L120-L121](../../packages/app-commands/src/commands/ancestral/run.rs#L120-L121), [packages/app-commands/src/commands/ancestral/model_file.rs#L29-L40](../../packages/app-commands/src/commands/ancestral/model_file.rs#L29-L40)). For a model document of a `timetree` run with a strict clock, each branch length is multiplied by the clock rate ([packages/treetime/src/gtr/model_document.rs#L163-L170](../../packages/treetime/src/gtr/model_document.rs#L163-L170)), so the reconstruction runs on branch lengths scaled by that rate
- **Without `--model-file`**: the setting names the unit of the document of `--output-model`, which then says `years` for a tree in substitutions per site ([packages/app-commands/src/commands/ancestral/run.rs#L137-L145](../../packages/app-commands/src/commands/ancestral/run.rs#L137-L145))

`fn check_dependent_settings()` checks `--branch-length-unit` only against the method ([packages/app-commands/src/commands/ancestral/args.rs#L409-L415](../../packages/app-commands/src/commands/ancestral/args.rs#L409-L415)), and the conflicts of `--build-tree` do not include it ([packages/app-commands/src/commands/ancestral/args.rs#L449-L451](../../packages/app-commands/src/commands/ancestral/args.rs#L449-L451)).

On `data/ebola/20` with `--build-tree --tree-builder native-parsimony --seed 7` and the model document of a strict-clock `timetree` run (rate 0.001), both units exit 0, and the Newick, node data and model outputs are identical, so the scaling has no visible effect on this dataset.

> [!IMPORTANT]
> **Investigation required.** Run the same combination on a dataset with longer branches and check whether the scaled branch lengths change the marginal states.

## Fix direction

Reject `--branch-length-unit` (or its value `years`) together with `--build-tree`, with a message that names the unit of the built tree.

## Affected code

- `packages/app-commands/src/commands/ancestral/args.rs`: `fn check_dependent_settings()` and the conflicts of `build_tree`
