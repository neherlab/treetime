# `raxml8` passes option combinations that RAxML 8 overrides, ignores, or rejects late

`--tree-builder-params` checks each field of the `raxml8` method alone (`Raxml8Params::validate()` in `packages/treetime/src/build/library_params/raxml8.rs`) and passes the fields as RAxML 8 flags. RAxML 8 changes some settings by the model, ignores fields under some searches, and fails some combinations only inside the library call, after TreeTime has read the alignment. Line numbers below refer to standard-RAxML `36ec361`.

> [!IMPORTANT]
> **Decision required.** How TreeTime treats the combinations below. Options:
>
> - Pass the fields as given and state each interaction in the doc comment of the field (the current rule: single-field checks only)
> - Reject the combinations that RAxML 8 ignores or rejects before the alignment is read, with the field paths in the message (exit status 2)
> - Accept them and log a warning that names the field that has no effect
>
> Rejection gives the error before the alignment is read and keeps `tree_build` true to the run. Each rule in TreeTime is one more copy of a rule of RAxML 8 to keep correct.

## CAT search ends under GAMMA

With `rates: cat` (the default of the `default` preset, as in `augur tree` and TreeTime 0.x), the searches run under CAT, then `doInference()` switches the model to GAMMA (`catToGamma()`, `multiple.c#L72-L85`, called at `#L1692`), or to GAMMA with invariable sites with `invariable_sites`, and optimizes the model and the best tree under GAMMA. The branch lengths of the result come from this GAMMA stage. `rates.categories` acts only on the search, and `gamma_median` (`-u`) acts on the GAMMA stage.

With `final_optimization: false` (`-F`) the run stops after the CAT searches; the result is the tree of the best CAT run without branch lengths (`patches/raxml8/0011-cat-only-best-tree.patch` of `build_phylo`). The result of `final_optimization: false` with `rates: gamma` is not checked.

## Settings that RAxML 8 changes

- **`invariable_sites` lowers `model_epsilon`**: with a share of invariable sites, RAxML 8 sets the model epsilon to 0.001 when it is larger (`axml.c#L13754-L13761`). A given `model_epsilon` above 0.001 has no effect, and the default 0.1 becomes 0.001
- **`rate_optimizer: brent` with `jc`, `k80`, `hky`**: BFGS optimizes only the GTR rates (`optimizeModel.c#L3462`), so `rate_optimizer` has no effect with the other models

## Combinations that fail inside the call

- **`save_memory` with `rates: gamma` and `invariable_sites`**: RAxML 8 rejects `-U` with GAMMA and invariable sites (`axml.c#L13956-L13961`) with `TT_STATUS_INVALID_PARAMETERS`. The check reads the rate model before the search, so `rates: cat` with `invariable_sites` and `save_memory` passes it, and the final stage then runs GAMMA with invariable sites under `-U`
- **`model: jc` or `k80` with `frequencies: estimated`** (`X` suffix): the base frequencies of these models are fixed at 0.25, and `models.c#L386-L393` asserts that RAxML does not optimize them. The upstream program aborts on the assertion; the archive turns an assertion into `TT_STATUS_INTERNAL` with the condition (`patches/raxml8/0004-library-errors.patch`)
- **`save_memory` on WebAssembly**: the generic kernels lack `-U`, and RAxML 8 rejects it there (`include/tt_raxml8.h` of `build_phylo`)

> [!IMPORTANT]
> **Investigation required.** Neither late failure above ran through the archive. Run `rates: cat` with `invariable_sites` and `save_memory`, and `model: jc` with `frequencies: estimated`, and record the status and the message of each.

## Searches that ignore fields

From `include/tt_raxml8.h` of `build_phylo` and the RAxML 8 source:

- **`parsimony` and `parsimony-stepwise-addition`** (`-y`, `-X`): RAxML 8 ends after the first start tree (`treeIO.c#L1939-L1943`), so every likelihood field (`model`, `frequencies`, `rates`, `model_epsilon`, `final_optimization`, `spr_radius`, `convergence_stop`) and `start_trees.count` have no effect, and the tree has no branch lengths
- **`experimental-e` and `experimental-f`** (`-f E`, `-f F`, marked experimental upstream): one fast search (`axml.c#L14159-L14161`) with the model epsilon 10 (`fastSearch.c#L1247`) and the SPR radius 20 (`fastSearch.c#L1279`), so `model_epsilon`, `spr_radius`, and `start_trees.count` have no effect; the search skips the check of the sequences (`axml.c#L13783-L13784`), so `undetermined_sequences: error` does not apply; the tree has no branch lengths (`fastSearch.c#L1313`)
- **`thorough-spr`** (`-f T`): one start tree, searched with the radii 1 to 10, so `start_trees.count` and `spr_radius` have no effect
- **`convergence_stop`** (`-D`) acts only on `rapid-hill-climbing`, `rapid-hill-climbing-no-cutoff`, and `random-order`

On `data/zika/86`, TreeTime parses branch-length-free RAxML 8 trees (`-y` and `-X`) and `treetime optimize --build-tree` estimates maximum-likelihood branch lengths on them, while `timetree --build-tree` can fail without branch lengths (it failed dating on `data/zika/86` with a negative clock rate).
