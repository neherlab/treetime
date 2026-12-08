# The input path walker of the config schema reads only the first matching `allOf` branch

`fn walk()` in `packages/app-commands/src/config/input_paths.rs` finds the input paths (`x-path`) inside nested settings, such as `alignment[i].path` and `alignment[i].annotation`. It treats `anyOf`, `oneOf` and `allOf` alike: `fn alternatives()` joins the branches of the three keywords, and `fn walk()` descends into the first branch that accepts the value and returns. Under JSON Schema semantics every branch of `allOf` applies at once, so a path field that only a later `allOf` branch declares is not visited.

The readers of the walker depend on a complete visit: `fn input_paths()` and `fn visit_input_paths()` give the paths that the server confines to its input roots (`packages/app-server/src/confine.rs`), the run input hash, and the path replacement of uploaded files.

## Current effect

None of the generated config schemas (`packages/schemas/input-config-*.schema.json`) contains `allOf`, so no setting reaches the defect today. A schema change that emits `allOf` would hide the path fields of its later branches from the walker, and the server would then not confine them.

## Fix direction

Walk every branch of `allOf`, and keep the first-match dispatch for `anyOf` and `oneOf`. `fn collect_roles()` already visits every branch of the three keywords.
