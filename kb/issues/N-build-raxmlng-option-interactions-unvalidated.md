# `raxml-ng` passes option combinations that RAxML-NG overrides or ignores

`--tree-builder-params` checks each field of the `raxml-ng` method alone (`RaxmlNgParams::validate()` in `packages/treetime/src/build/library_params/raxml_ng.rs`) and passes the given fields to the archive as RAxML-NG options. RAxML-NG 2.0.4 lets some options change others, ignores some fields under some topology searches, and changes one setting by the size of the alignment. A run then uses settings other than the ones that `tree_build` records, without an error. Line numbers below refer to RAxML-NG `c6e3e1f` (tag `2.0.4`).

> [!IMPORTANT]
> **Decision required.** How TreeTime treats the combinations below. Options:
>
> - Pass the fields as given and state each interaction in the doc comment of the field (the current rule: single-field checks only)
> - Reject the combinations that RAxML-NG overrides or ignores before the alignment is read, with the field paths in the message (exit status 2)
> - Accept them and log a warning that names the field that has no effect
>
> Rejection keeps `tree_build` true to the run, but it duplicates rules of RAxML-NG that can change with a new version. Pass-through follows RAxML-NG exactly, but a user learns of an ignored field only from the documentation.

## Options that change other options

The archive gives the option tokens to the RAxML-NG parser in request order (`include/tt_raxmlng.h` of `build_phylo`), and several options also set the fields of other options, so the order decides the result. `RaxmlNgParams::library_input()` emits `--fast`, then `--opt-topology` with its NNI values, `--stop-rule`, `--tree`, `--pythia-trees`, the `--extra` start-tree tokens, and then `--lh-epsilon` and the other fields.

- **`--fast`** (`src/CommandLineParser.cpp#L1588-L1592`, `set_fast_options()` at `#L316-L330`): sets the `simplified` topology search, the `kh-mult` stop rule, parsimony SPR moves, EM-Brent FreeRate optimization, turns the difficulty prediction (Pythia) off, and sets one parsimony start tree when no `--tree` came before it. TreeTime emits it first, so every given field overrides it
- **`--lh-epsilon`** (`#L875-L882`): also sets the stop rule to `off`. TreeTime emits it after `--stop-rule`, so a run with both `stop_rule` and `lh_epsilon` runs without a stop rule, and the `fast` preset with `lh_epsilon` loses its `kh-mult` rule.
- **`--opt-topology simplified`** (`#L1545-L1547`) turns Pythia off. **`--opt-topology adafast`** (`#L1548-L1551`) sets the `kh-mult` stop rule and turns Pythia on, also after `--fast`
- **`adaptive` and `adafast` without a difficulty score** run the classic search (`src/Optimizer.cpp#L81-L90`). Example: the `fast` preset with `topology: adaptive` runs the classic search, because `--fast` turned Pythia off
- **Start trees**: the archive accepts no `--adaptive` token, so the adaptive start trees stay the default of every search without `fast` (`src/CommandLineParser.cpp#L1662-L1670`). Their count follows the difficulty prediction, which runs unless Pythia is off; without a difficulty score RAxML-NG starts from 10 random and 10 parsimony trees (`src/main.cpp#L1383-L1388`)

## Settings that RAxML-NG changes

- **`rate_scalers: off` above 2,000 sequences**: RAxML-NG turns the per-rate scalers on for alignments of more than 2,000 sequences unless `--force` turns this safety check off (`src/main.cpp#L1037-L1049`, `RAXML_RATESCALERS_TAXA`). The archive passes only `--force perf_threads`, so `off` has no effect above 2,000 sequences. The archive header and `pins/raxmlng.options.yaml` of `build_phylo` state the override
- **`rate_scalers: on` without rate categories**: the scalers apply only to models with more than one rate category (`src/TreeInfo.cpp#L862`)
- **`pattern_compression: false` with Pythia on** fails with "Pythia and adaptive tree search require pattern compression!" and the hint to add `--adaptive off` (`src/main.cpp#L980-L984`). The archive accepts no `--adaptive`, so the hint does not apply to TreeTime; the combination works only with `fast` or `topology: simplified`, and never with `topology: adafast`

## Fields that some searches ignore

From the readers of each field in `src/Optimizer.cpp`:

| Field              | Read by                                                                                                | Ignored by                                               |
| ------------------ | ------------------------------------------------------------------------------------------------------ | -------------------------------------------------------- |
| `stop_rule`        | the adaptive procedure (`#L342-L393`): `simplified`, and `adaptive`, `adafast` with a difficulty score | `classic`, `rbs`, `nni`, `none`                          |
| `spr_radius`       | the classic and the adaptive procedure (`#L166-L167`, `#L440-L443`, `#L549-L550`)                      | `rbs` (radius 5 to 15 at random, `#L693`), `nni`, `none` |
| `spr_cutoff`       | the classic, the adaptive, and the `rbs` procedure (`#L228`, `#L469`, `#L695`)                         | `nni`, `none`                                            |
| `difficulty_trees` | the difficulty prediction (`src/main.cpp#L1990-L1999`)                                                 | `fast`, `simplified` (Pythia off)                        |

## Difficulty prediction with many trees

`difficulty_trees` accepts 2 to 65,535 (`--pythia-trees`). The difficulty prediction computes the Robinson-Foulds distances of these parsimony trees with `RFDistCalculator::calc_rfdist()` (`src/topology/RFDistCalculator.cpp#L103-L156`, called through `DifficultyPredictor::predict_difficulty()`):

- The distance matrix holds n² 4-byte entries: 17.2 GB for 65,535 trees
- The sum of all distances is an `int` (`std::accumulate(..., 0)` at `#L138`). The sum is at most n(n-1)(m-3) for n trees of m sequences, so it can pass 2,147,483,647 from about 1,038 trees of 2,000 sequences. The signed overflow is undefined behavior and gives a wrong average distance, which sets the difficulty score and the number of start trees

> [!IMPORTANT]
> **Investigation required.** The overflow and the memory use come from the source only. Run the difficulty prediction with a tree count above the overflow bound on a large alignment and compare the logged difficulty with a run of fewer trees.

## Model selection is missing from `tree_build`

`model: { kind: auto }` passes `--model DNA`, and the model selection of RAxML-NG picks the model. RAxML-NG logs the pick ("Best model(s):", `src/modeltest/ModelTest.cpp#L257`), but `TreeBuildProvenance` (`packages/treetime/src/build/build_tree.rs`) stores only `auto`. The output does not say which model built the tree, so the run cannot be repeated with a fixed model.

> [!IMPORTANT]
> **Decision required.** Record the selected model in `tree_build` or keep only `auto`. A record needs a result field in the request/result ABI of `build_phylo` (`include/tt_build.h` has none) or a parse of the log line, which depends on the wording of RAxML-NG.

## Removed sequences

RAxML-NG removes the sequences that `undetermined_sequences: remove` or `duplicate_sequences: remove` selects before the search (`src/main.cpp#L620-L627`, `#L667-L675`, `#L686-L687`), and the tree that the archive returns lacks them (`include/tt_raxmlng.h` of `build_phylo`). `duplicate_sequences: regraft` puts the duplicates back into the final tree (`regraft_duplicate_seqs()`, `src/main.cpp#L1461`).

### Current behavior

The parameter check accepts `remove`, but every build in which RAxML-NG removes a sequence fails in the shared library builder of TreeTime, before any later step such as dating. `fn library_tree()` in `packages/treetime/src/build/library.rs`, called by `fn build_with_library()`, requires one tip per sequence of the alignment and returns `OperationError::InferenceFailed`. Probe: a program linked with the RAxML-NG archive, through the library builder of the `treetime` crate (not the `treetime` CLI), on `data/zika/86` plus one copy of a sequence, with `duplicate_sequences: remove`. The archive returned a tree of 79 tips for 87 sequences, and the build failed with "The tree has 79 tips with 79 distinct sequence names, but the alignment has 87 sequences". A build with only `undetermined_sequences: remove` takes the same path when the alignment has a sequence of only undetermined values. The `--tree-builder-params` path of the CLI commands calls the same builder; it was not run.

### Desired behavior

> [!IMPORTANT]
> **Decision required.** What `remove` does in TreeTime. Options:
>
> - Drop `remove` from `undetermined_sequences` and `duplicate_sequences` and offer `keep`, `regraft` (duplicates only), and `error`. Every built tree then holds every sample, as the analyses after the build expect
> - Accept a tree without the removed samples: the builder checks that each tip names a sequence, drops the removed samples from the later steps, and names them in a warning. The dates, metadata, and outputs of these samples are then missing
> - Keep `remove` and reject it before the alignment is read, with a message that names `regraft` or `keep`
>
> The current failure comes late, after the whole search, and its message does not name the field that caused it.

## Fix direction

These corrections hold for every option of the decisions above:

- Emit `--stop-rule` after `--lh-epsilon`, so that a given `stop_rule` takes effect, as given fields do after `--fast`
