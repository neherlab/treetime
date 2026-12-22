# Build tree Auspice result view has no colorings and falls back to country

Opening the result view of a Build tree (`build`) run on `data/zika/86` in the web app (`app-web2`, `/new?jobs=1`) renders the 86-sample tree with a gray unknown legend and no color options, regardless of the chosen method (observed with `raxml-ng`, `raxml8`, `veryfasttree`, and a `native-nj` control).

Browser console output on load:

- `Error detected trying to set colorBy to country  as there are no color options defined in the JSONs!`
- `Error creating color scales. Details: colorBy is 'none'. Falling back to a default, uninformative color scale.`
- React StrictMode warning for `UNSAFE_componentWillReceiveProps` in Auspice's `ColorBy` component

## Cause

- `fn run_build()` in `packages/app-commands/src/commands/build/run.rs#L59-L68` builds `AnnotatedGraph` with `sequences: None`, `dates: None`, and `traits: None` (carrying only topology and `Divergence::CumulativeBranchLength`) before calling `write_run_tree_outputs()`
- `fn auspice_data()` in `packages/app-output/src/auspice.rs#L70-L95` appends entries to `meta.colorings` only when `graph.dates.is_some()` (`num_date`, `bad_branch`), `graph.traits.is_some()` (the trait attribute), or `has_mutations` (`gt`). When all three are absent (as in `build`, and also in run-level Auspice trees without sequence mutations from `packages/app-commands/src/commands/prune/run.rs#L141-L151` and `packages/app-commands/src/commands/optimize/run.rs#L184-L197`), `meta.colorings` is empty (`[]`) and `display_defaults.color_by` is `None`
- `fn display_auspice()` in `packages/app-backend/src/results/auspice.rs#L28-L36` attaches muted palettes only to existing entries of `auspice.data.meta.colorings` and adds no coloring when the list is empty
- `fn CommandResults()` (`packages/app-ui/src/runs/RunPage.tsx#L248`) renders `build` runs with `TreeOnlyResults` (`packages/app-ui/src/runs/TreeOnlyResults.tsx#L43`), which passes `colorBy={undefined}` to `TreeView` -> `TreeWorkspace` (`packages/app-ui/src/runs/TreeWorkspace.tsx#L39`) -> `loadedStore()` (`packages/app-ui/src/auspice/store-hooks.ts#L137-L148`). Auspice receives no colorings, attempts its default `country` coloring, logs both console errors, and falls back to an uninformative gray scale. Meanwhile `fn SidebarControls()` (`packages/app-ui/src/auspice/AuspiceSidebar.tsx#L8`, `#L60`) mounts Auspice's `ColorBy` component, which still defines `UNSAFE_componentWillReceiveProps`

## Fix direction

> [!IMPORTANT]
> **Decision required.** Choose how divergence-only Auspice trees should behave in the result view: emit a continuous coloring (such as divergence `div`) from `packages/app-output/src/auspice.rs` when dates, traits, and mutations are absent, or handle empty `meta.colorings` cleanly in the embedded Auspice integration without triggering the `country` fallback error and empty legend. The separate `UNSAFE_componentWillReceiveProps` warning comes from upstream Auspice's `ColorBy` component and requires either an Auspice patch or an upstream upgrade.
