---
title: Command overview
description: How the TreeTime commands relate, and which inputs each one uses.
---

Many of TreeTime's commands define related workflows that contain each other partly.
The main difference between different workflows are whether they

- use sequence information (optional in some)
- use date information

`homoplasy` and `mugration` are thin wrappers around ancestral reconstruction.

## Tree building

`timetree`, `ancestral`, `homoplasy`, and `optimize` read their tree with `--tree`. With `--build-tree` they build it from the sequences of `--alignment` instead, in the same process, and continue with that tree. `treetime build` builds a tree and writes it, without a further analysis. `clock` and `mugration` take no alignment to build from: build the tree with `treetime build` and give it with `--tree`.

```sh
treetime build --alignment aln.fasta --tree-builder native-parsimony --output-tree-nwk tree.nwk
treetime timetree --build-tree --alignment aln.fasta --tree-builder iqtree --metadata metadata.tsv --output-all out/
```

Several `--alignment` files are joined by sample name for the build; each file must hold the same samples. The built tree passes through Newick and enters the command as an input tree would, so a run with `--build-tree` gives the same result as `treetime build` followed by `--tree` with the same `--seed`. The built tree keeps the branch lengths of the method: maximum-likelihood branch lengths by default for `cmaple`, `iqtree`, `fasttree`, `raxml-ng`, `raxml8`, and `veryfasttree`, and for the native methods the number of mutations on the branch divided by the alignment length. Exceptions:

- `raxml8` returns a tree without branch lengths when `search` is `parsimony` (`-y`), `parsimony-stepwise-addition` (`-X`), `experimental-e` (`-f E`), or `experimental-f` (`-f F`), or when `final_optimization` is `false` (`-F`) in `rapid-hill-climbing`, `rapid-hill-climbing-no-cutoff`, or `random-order`. TreeTime parses those trees and `treetime optimize --build-tree` estimates maximum-likelihood branch lengths on them, while `timetree --build-tree` can fail without branch lengths (for example, `raxml8` `-y` and `-X` trees failed dating on `zika/86` with a negative clock rate)
- `veryfasttree` with `maximum_likelihood: {"kind": "off"}` (`-noml`) skips maximum-likelihood moves and retains minimum-evolution branch lengths. During ML optimization, `precision: "double"` uses a `5e-9` minimum branch-length bound and `precision: "single"` uses a `5e-4` bound; these are ML optimization bounds rather than output guarantees (for example, `rates.gamma: true` rescales branch lengths after ML optimization)
- `raxml-ng` with `optimize_branches: false` (`--opt-branches off`) skips whole-tree iterative branch-length optimization passes; local branch-length updates during SPR and NNI topology moves still run unless `topology` is `{"kind": "none"}`

`treetime optimize --build-tree` gives the built tree TreeTime's maximum-likelihood branch lengths. `--build-tree` keeps the root that the method returns, so it cannot be combined with `--keep-root`, and it cannot be combined with `--tree`, `--segment-trees`, `--segment-alignments`, or `--allow-missing-sequences`.

### Methods

Every tree build requires `--tree-builder` with one of these methods:

| Method             | Program                        | Presets                    |
| ------------------ | ------------------------------ | -------------------------- |
| `native-parsimony` | TreeTime                       | `default`                  |
| `native-nj`        | TreeTime                       | `default`                  |
| `cmaple`           | CMAPLE, maximum likelihood     | `default`                  |
| `iqtree`           | IQ-TREE, maximum likelihood    | `fast`, `thorough`, `full` |
| `fasttree`         | FastTree, approximately ML     | `default`                  |
| `raxml-ng`         | RAxML-NG, maximum likelihood   | `default`, `fast`          |
| `raxml8`           | RAxML 8, maximum likelihood    | `default`                  |
| `veryfasttree`     | VeryFastTree, approximately ML | `default`                  |

- `native-parsimony` places the samples one by one at their most parsimonious position, then refines the tree by subtree pruning and regrafting
- `native-nj` builds a starting tree by neighbor joining on Jukes-Cantor distances, then refines it as `native-parsimony` does
- `iqtree` presets: `fast` (default) is the setting of `augur tree`, `thorough` the setting of the Nextstrain SARS-CoV-2 workflow, `full` the default of IQ-TREE
- `raxml-ng` presets: `default` runs RAxML-NG's adaptive search under `GTR+G4m` with difficulty-predicted start trees; `fast` runs `--fast` (one parsimony start tree, simplified search, `kh-mult` stop rule, parsimony SPR moves, EM-Brent FreeRate optimization, no difficulty prediction)
- `raxml8` preset: `default` runs `-f d -m GTRCAT -c 25` with the run's `--seed` (searches under CAT and finishes with GAMMA optimization; `augur tree --method raxml` and TreeTime 0.x use the same search and model flags with the fixed seed `-p 235813`)
- `veryfasttree` preset: `default` runs the nucleotide defaults of VeryFastTree in double precision (`-double-precision`, Jukes-Cantor with 20 CAT rate categories, no support values, deterministic multi-threaded mode)

`cmaple`, `iqtree`, `fasttree`, `raxml-ng`, `raxml8`, and `veryfasttree` are available when the build of TreeTime links the archives of these libraries; `native-parsimony` and `native-nj` are always available. `raxml-ng` and `raxml8` require at least 4 sequences; the other methods require at least 3.

### Choosing a method

TreeTime runs the named method on every alignment. Each of the first five methods built nine datasets of the TreeTime repository with seed 1, and `timetree` dated each built tree; the table gives the relative error of the clock rate against the dated reference tree of the dataset:

| Method             | Within 0.03 of the reference clock rate  | Larger errors or failures                                                                 |
| ------------------ | ---------------------------------------- | ----------------------------------------------------------------------------------------- |
| `native-parsimony` | mpox, ebola, zika, RSV, flu, dengue, TB  | SARS-CoV-2 (0.30), Lassa (1.84)                                                           |
| `native-nj`        | mpox, ebola, zika, RSV, flu, dengue, TB  | SARS-CoV-2 (0.12), Lassa (0.27)                                                           |
| `cmaple`           | ebola, zika, flu                         | RSV (0.043), SARS-CoV-2 (0.49), TB (0.24); fails on mpox; over 30 min on dengue and Lassa |
| `iqtree`           | ebola, zika, RSV, flu, dengue, Lassa, TB | SARS-CoV-2 (0.13, one seed in three gives a third of the rate); over 30 min on mpox       |
| `fasttree`         | ebola, zika, flu, dengue, TB             | RSV (0.12), Lassa (0.12); over 30 min on SARS-CoV-2                                       |

The datasets range from 86 to 5,100 sequences and from 216 to 197,209 sites; several reference trees are IQ-TREE trees, which favors `iqtree`. The root dates follow the clock rates, except on Lassa, where every method places the root 16 years or more from the reference date. The times are from 8 threads on one workstation.

Dating accuracy for `raxml-ng`, `raxml8`, and `veryfasttree` is not yet measured on these nine datasets. Notes from upstream program probes on `data/zika/86`, `data/flu/h3n2/500`, and `data/rsv/a/2000`:

- **`raxml-ng` runtime on large alignments**: `default` runs an adaptive multi-start search (`data/flu/h3n2/500`: 119 to 267 s with 4 to 8 threads; `data/rsv/a/2000`: over 34 min even with one parsimony start tree). Use `preset: "fast"` when runtime matters on larger alignments
- **`raxml8` runtime and compatibility**: `default` runs the search and model flags of `augur tree --method raxml` and TreeTime 0.x (`-f d -m GTRCAT -c 25`), taking the seed from `--seed` in place of their fixed `-p 235813` (pass `--seed 235813` to match their seed). On SSE3 it took 22 s on `data/flu/h3n2/500` with 4 threads (63 s with 1 thread), and 3,577 s on `data/rsv/a/2000` with 8 threads
- **`veryfasttree` speed, score, and precision**: in double precision, VeryFastTree ran faster than FastTree 2.2.0 on `data/rsv/a/2000` (136 s vs 206 s with 4 threads; 225 s vs 311 s with 1 thread) while finding trees with lower log-likelihoods (by 1 to 3 units on `data/flu/h3n2/500`, and by 99 to 511 units on `data/rsv/a/2000`). In ML branch-length optimization, `precision: "double"` (the default) uses a `5e-9` lower bound and `precision: "single"` uses a `5e-4` lower bound (optimization bounds, not output guarantees: `-noml` retains minimum-evolution lengths and `rates.gamma: true` rescales branch lengths afterward); the higher single-precision bound can distort short branches in closely related outbreak datasets

### Parameters

`--tree-builder-params` takes a JSON or YAML map with one entry, named after the method of `--tree-builder`. The entry holds an optional `preset` and the fields of the method; each field left out takes its value from the preset:

```sh
treetime build --alignment aln.fasta --tree-builder iqtree \
  --tree-builder-params '{"iqtree": {"preset": "thorough", "initial_trees": 20}}' --output-tree-nwk tree.nwk
treetime build --alignment aln.fasta --tree-builder raxml-ng \
  --tree-builder-params '{"raxml-ng": {"preset": "fast"}}' --output-tree-nwk tree.nwk
treetime build --alignment aln.fasta --tree-builder raxml8 \
  --tree-builder-params '{"raxml8": {"rates": {"kind": "gamma"}}}' --output-tree-nwk tree.nwk
treetime build --alignment aln.fasta --tree-builder veryfasttree \
  --tree-builder-params '{"veryfasttree": {"model": "gtr", "precision": "double"}}' --output-tree-nwk tree.nwk
```

| Method             | Fields                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| ------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `native-parsimony` | `order`, `batch_size`, `spr_rounds`, `fitch_refresh`, `rebuild_radius`, `rebuild_max_leaves`, `rebuild_orders`                                                                                                                                                                                                                                                                                                                                |
| `native-nj`        | `top_hits_factor`, `spr_rounds`, `fitch_refresh`, `rebuild_radius`, `rebuild_max_leaves`, `rebuild_orders`                                                                                                                                                                                                                                                                                                                                    |
| `cmaple`           | `model`                                                                                                                                                                                                                                                                                                                                                                                                                                       |
| `iqtree`           | `model`, `initial_trees`, `stop`, `model_epsilon`, `polytomies`                                                                                                                                                                                                                                                                                                                                                                               |
| `fasttree`         | `model`, `rates`                                                                                                                                                                                                                                                                                                                                                                                                                              |
| `raxml-ng`         | `fast`, `model`, `topology`, `stop_rule`, `start_trees`, `difficulty_trees`, `parsimony_spr`, `parsimony_branch_lengths`, `lh_epsilon`, `lh_epsilon_triplet`, `spr_radius`, `spr_cutoff`, `branch_length_min`, `branch_length_max`, `branch_length_method`, `optimize_model`, `optimize_branches`, `freerate_method`, `pattern_compression`, `likelihood_kernel`, `rate_scalers`, `undetermined_sequences`, `duplicate_sequences`, `outgroup` |
| `raxml8`           | `search`, `model`, `frequencies`, `rate_optimizer`, `rates`, `final_optimization`, `rate_heterogeneity`, `gamma_median`, `invariable_sites`, `ascertainment_bias`, `model_epsilon`, `start_trees`, `spr_radius`, `convergence_stop`, `pattern_compression`, `save_memory`, `undetermined_sequences`, `outgroup`                                                                                                                               |
| `veryfasttree`     | `model`, `rates`, `precision`, `gtr_rates`, `gtr_frequencies`, `neighbor_joining`, `join_weighting`, `distance`, `pseudocount_weight`, `minimum_evolution`, `slow_nni`, `maximum_likelihood`, `threads_mode`, `threads_level`, `partitioning_window`, `exp`                                                                                                                                                                                   |

The `--help` text and the JSON schema of the config file (`treetime schema write`) describe each field with its range. An entry for another method than the one of `--tree-builder` is an error. In a config file, the same map is the value of `tree_builder_params`; a value on the command line replaces the map of the file. TreeTime checks single-field types and ranges before reading the alignment and passes given fields to the library without cross-field validation.

#### `raxml-ng` parameters

Fields left out take the RAxML-NG default unless the `fast` preset sets them. Tagged objects use `"kind"`.

| Field                      | Values and range                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             | Default / notes                                                                                                                                                                                                                                                                                                                                                                   |
| -------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `fast`                     | `true` or `false` (`--fast`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | `false` (`default`), `true` (`fast`). Other given fields override `--fast`                                                                                                                                                                                                                                                                                                        |
| `model`                    | `{"kind": "auto"}` (`--model DNA`) or `{"kind": "specified", ...}` with `substitution` (22 DNA models), `substitution_rates` (`> 0`), `frequencies` (`default`, `counted`, `estimated`, `fixed` with `a`/`c`/`g`/`t > 0`), `invariable_sites` (`none`, `estimated`, `empirical`, `fixed` with `proportion` in `[0, 1)`), `rates` (`none`, `gamma` with `categories` 2 to 1000, `mode` `mean` or `median`, optional `alpha > 0`, or `free-rate` with `categories` 2 to 1000 and optional `rates`/`weights > 0`), `ascertainment_bias` (`none`, `lewis`, `felsenstein` with `weight` 0 to 2,147,483,647, `stamatakis` with `a`/`c`/`g`/`t` 0 to 2,147,483,647) | `GTR+G4m`. With `auto`, `tree_build` records `auto`                                                                                                                                                                                                                                                                                                                               |
| `topology`                 | `{"kind": "adaptive" \| "simplified" \| "classic" \| "rbs" \| "none"}`, `{"kind": "adaptive-fast", "nni_tolerance": > 0, "nni_epsilon": > 0}`, or `{"kind": "nni", "tolerance": > 0, "epsilon": > 0}`                                                                                                                                                                                                                                                                                                                                                                                                                                                        | `adaptive` (`--opt-topology`). For NNI modes, `tolerance`/`nni_tolerance` (default 1.0) is the log-likelihood gain threshold for continuing rounds after 10 rounds while interchanges continue, and `epsilon`/`nni_epsilon` (default 10) is the local branch-length optimization epsilon. The archive seeds the random state of `rbs` from the run seed to avoid an upstream hang |
| `stop_rule`                | `off`, `kh`, `kh-mult`, `sn-rell`, `sn-normal` (`--stop-rule`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               | From topology (`sn-rell` and `sn-normal` are sampling-noise criteria). Read by `simplified`, and by `adaptive`/`adaptive-fast` with difficulty prediction; emitted after `--lh-epsilon`                                                                                                                                                                                           |
| `start_trees`              | `{"kind": "auto"}` or `{"kind": "counts", "random": 0..1073741823, "parsimony": 0..1073741823}` with sum `>= 1` (`--tree`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   | Omitted: difficulty-predicted (10 random + 10 parsimony without prediction), or 1 parsimony under `fast`. Explicit `{"kind": "auto"}` overrides `fast` with `--tree auto` and falls back to 10 random + 10 parsimony unless `topology` is `adaptive-fast`                                                                                                                         |
| `difficulty_trees`         | Integer 2 to 65,535 (`--pythia-trees`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | 24                                                                                                                                                                                                                                                                                                                                                                                |
| `parsimony_spr`            | `true` or `false` (`--extra pars-spr` / `pars-nospr`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        | `false` (`true` under `fast`)                                                                                                                                                                                                                                                                                                                                                     |
| `parsimony_branch_lengths` | `parsimony` or `fixed` (`--extra brlen-start-*`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             | `parsimony`                                                                                                                                                                                                                                                                                                                                                                       |
| `lh_epsilon`               | Float `> 0` (`--lh-epsilon`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | 10. Turns off the stop rule unless `stop_rule` is given                                                                                                                                                                                                                                                                                                                           |
| `lh_epsilon_triplet`       | Float `>= 0` (`--lh-epsilon-triplet`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        | 1000                                                                                                                                                                                                                                                                                                                                                                              |
| `spr_radius`               | `{"kind": "auto"}` or `{"kind": "fixed", "radius": 1..2147483647}` (`--spr-radius`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | `auto`                                                                                                                                                                                                                                                                                                                                                                            |
| `spr_cutoff`               | `{"kind": "off"}` or `{"kind": "fixed", "cutoff": > 0}` (`--spr-cutoff`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     | `1.0`, multiplier of the mean log-likelihood decrease for stopping SPR descent into subtrees                                                                                                                                                                                                                                                                                      |
| `branch_length_min`        | Float `>= 1e-300` (`--blmin`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                | `1e-6`. Also controls output decimal precision                                                                                                                                                                                                                                                                                                                                    |
| `branch_length_max`        | Float `> 0` (`--blmax`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      | 100. Must exceed `branch_length_min`                                                                                                                                                                                                                                                                                                                                              |
| `branch_length_method`     | `nr-fast`, `nr-safe`, `nr-oldfast`, `nr-oldsafe`, `nr-fallback`, `nr-global` (`--blopt`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     | `nr-fast`                                                                                                                                                                                                                                                                                                                                                                         |
| `optimize_model`           | `true` or `false` (`--opt-model`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            | `true`                                                                                                                                                                                                                                                                                                                                                                            |
| `optimize_branches`        | `true` or `false` (`--opt-branches`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         | `true`. `false` skips whole-tree iterative branch-length optimization passes (local SPR/NNI branch updates still run unless `topology` is `none`)                                                                                                                                                                                                                                 |
| `freerate_method`          | `auto`, `em-bfgs`, `em-brent`, `lbfgsb` (`--opt-freerate`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   | `auto` (`em-brent` under `fast`)                                                                                                                                                                                                                                                                                                                                                  |
| `pattern_compression`      | `true` or `false` (`--pat-comp`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             | `true`. Required by adaptive search and difficulty prediction                                                                                                                                                                                                                                                                                                                     |
| `likelihood_kernel`        | `site-repeats`, `tip-inner`, `plain`                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         | `site-repeats`                                                                                                                                                                                                                                                                                                                                                                    |
| `rate_scalers`             | `auto`, `on`, `off` (`--rate-scalers`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | `auto`. Applies only with more than one rate category; RAxML-NG enables scalers above 2,000 sequences even with `off`                                                                                                                                                                                                                                                             |
| `undetermined_sequences`   | `keep`, `remove`, `error` (`--extra seq-allgap-*`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           | `keep` (RAxML-NG fails by default). `remove` omits all-undetermined sequences from the tree and downstream inference                                                                                                                                                                                                                                                              |
| `duplicate_sequences`      | `keep`, `regraft`, `remove`, `error` (`--extra seq-dup-*`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   | `keep`. `regraft` searches without duplicates and reattaches them; `remove` omits removed duplicates from the tree and downstream inference                                                                                                                                                                                                                                       |
| `outgroup`                 | List of distinct sample names (`--outgroup`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | Empty. Draws the tree from those samples without changing the search; unknown names fail before the library call                                                                                                                                                                                                                                                                  |

For `free-rate` models, fixed `rates` without `weights` use equal category weights, while fixed `weights` require `rates`.

By default, `undetermined_sequences` and `duplicate_sequences` stay `keep` and TreeTime performs no extra filtering. When `remove` is explicitly requested for either setting, RAxML-NG chooses the retained tips and omits the removed sequences from the returned tree; TreeTime continues inference on those retained tips, so the removed samples are absent from downstream outputs.

#### `raxml8` parameters

| Field                    | Values and range                                                                                                                                                                                                                           | Default / notes                                                                                                                                                                                                                                                      |
| ------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `search`                 | `rapid-hill-climbing` (`-f d`), `rapid-hill-climbing-no-cutoff` (`-f o`), `random-order` (`-f t`), `thorough-spr` (`-f T`), `experimental-e` (`-f E`), `experimental-f` (`-f F`), `parsimony` (`-y`), `parsimony-stepwise-addition` (`-X`) | `rapid-hill-climbing`. `thorough-spr` and `experimental-e`/`experimental-f` skip CAT-to-GAMMA; the last four values return a tree without branch lengths; `experimental-e` and `experimental-f` ignore `outgroup`                                                    |
| `model`                  | `jc` (`--JC69`), `k80` (`--K80`), `hky` (`--HKY85`), `gtr`                                                                                                                                                                                 | `gtr`                                                                                                                                                                                                                                                                |
| `frequencies`            | `empirical`, `estimated` (`X` suffix)                                                                                                                                                                                                      | `empirical`                                                                                                                                                                                                                                                          |
| `rate_optimizer`         | `bfgs`, `brent` (`--no-bfgs`)                                                                                                                                                                                                              | `bfgs` (applies to GTR rates)                                                                                                                                                                                                                                        |
| `rates`                  | `{"kind": "cat", "categories": 1..1000}` (`-m GTRCAT -c`) or `{"kind": "gamma"}` (`-m GTRGAMMA`)                                                                                                                                           | `cat` with 25 categories. CAT searches in `rapid-hill-climbing`, `rapid-hill-climbing-no-cutoff`, and `random-order` finish with a GAMMA optimization stage unless `final_optimization` is `false`; `thorough-spr` and `experimental-e`/`experimental-f` stay in CAT |
| `final_optimization`     | `true` or `false` (`-F` when `false`)                                                                                                                                                                                                      | `true`. With `false` in `rapid-hill-climbing`, `rapid-hill-climbing-no-cutoff`, or `random-order`, skips final optimization and returns the best run's tree without branch lengths and without `outgroup` orientation                                                |
| `rate_heterogeneity`     | `true` or `false` (`-V` when `false`)                                                                                                                                                                                                      | `true`. Only CAT accepts `false`                                                                                                                                                                                                                                     |
| `gamma_median`           | `true` or `false` (`-u`)                                                                                                                                                                                                                   | `false`                                                                                                                                                                                                                                                              |
| `invariable_sites`       | `true` or `false` (`I` suffix)                                                                                                                                                                                                             | `false`. RAxML 8 lowers `model_epsilon` to `0.001` when higher                                                                                                                                                                                                       |
| `ascertainment_bias`     | `none`, `lewis` (`ASC_` prefix with `--asc-corr lewis`)                                                                                                                                                                                    | `none`                                                                                                                                                                                                                                                               |
| `model_epsilon`          | Float `>= 1e-6` (`-e`)                                                                                                                                                                                                                     | `0.1`. Ignored by `experimental-e` and `experimental-f`                                                                                                                                                                                                              |
| `start_trees`            | `{"kind": "parsimony" \| "random", "count": 1..1000}` (`-d`, `-N`)                                                                                                                                                                         | `parsimony`, `count: 1`. `count` applies to `-f d`, `o`, and `t`                                                                                                                                                                                                     |
| `spr_radius`             | `{"kind": "auto"}` or `{"kind": "fixed", "radius": 1..2147483647}` (`-i`)                                                                                                                                                                  | `auto`. Applies to `-f d`, `o`, and `t`                                                                                                                                                                                                                              |
| `convergence_stop`       | `true` or `false` (`-D`)                                                                                                                                                                                                                   | `false`. Stops `-f d`, `o`, and `t` when Robinson-Foulds distance between two SPR cycles is below 1%                                                                                                                                                                 |
| `pattern_compression`    | `true` or `false` (`-H` when `false`)                                                                                                                                                                                                      | `true`                                                                                                                                                                                                                                                               |
| `save_memory`            | `true` or `false` (`-U`)                                                                                                                                                                                                                   | `false`. Rejected with `GAMMA` + `invariable_sites` and unavailable in generic WebAssembly builds                                                                                                                                                                    |
| `undetermined_sequences` | `keep` (`-O`), `error`                                                                                                                                                                                                                     | `keep` (RAxML 8 rejects all-undetermined sequences by default)                                                                                                                                                                                                       |
| `outgroup`               | List of distinct sample names (`-o`)                                                                                                                                                                                                       | Empty. Unknown names fail before the library call; ignored by `experimental-e`, `experimental-f`, and when `final_optimization` is `false` in `rapid-hill-climbing`, `rapid-hill-climbing-no-cutoff`, or `random-order`                                              |

#### `veryfasttree` parameters

| Field                 | Values and range                                                                                                                                                 | Default / notes                                                                                                                                                                                    |
| --------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `model`               | `jc`, `gtr` (`-gtr`)                                                                                                                                             | `jc`                                                                                                                                                                                               |
| `rates`               | `{"kind": "none"}` (`-nocat`) or `{"kind": "cat", "categories": 2..1000, "gamma": true \| false}` (`-cat`, `-gamma`)                                             | `cat` with 20 categories, `gamma: false`. `gamma: true` rescales branch lengths under discrete gamma after ML optimization                                                                         |
| `precision`           | `double` (`-double-precision`), `single`                                                                                                                         | `double` (`5e-9` ML optimization lower bound). `single` uses a `5e-4` ML optimization lower bound (not an output guarantee; `-noml` keeps minimum-evolution lengths and `-gamma` rescales lengths) |
| `gtr_rates`           | `{"ac", "ag", "at", "cg", "ct", "gt"}` each `>= 1e-5` (`-gtrrates`)                                                                                              | Estimated with GTR. Implies GTR and fixes frequencies at 0.25 unless `gtr_frequencies` is set                                                                                                      |
| `gtr_frequencies`     | `{"a", "c", "g", "t"}` each `>= 1e-5` (`-gtrfreq`)                                                                                                               | Estimated with GTR alone. VeryFastTree 4.0.5's parser sums the first four GTR rates instead of frequencies, so it requires matching `gtr_rates`                                                    |
| `neighbor_joining`    | `{"kind": "exhaustive"}` (`-slow`), `{"kind": "visible-set"}` (`-notop`), or `{"kind": "top-hits", "fastest", "multiplier", "close", "refresh", "second_level"}` | `top-hits` (`multiplier: 1`, `refresh: 0.8`, `second_level: false`). VeryFastTree 4.0.5's parser rejects every `close`; `second_level` is ignored with >1 thread                                   |
| `join_weighting`      | `nj` (`-nj`), `bionj` (`-bionj`)                                                                                                                                 | VeryFastTree default                                                                                                                                                                               |
| `distance`            | `jukes-cantor`, `uncorrected` (`-rawdist`)                                                                                                                       | `jukes-cantor`                                                                                                                                                                                     |
| `pseudocount_weight`  | Float `>= 0` (`-pseudo`)                                                                                                                                         | `0`                                                                                                                                                                                                |
| `minimum_evolution`   | `{"kind": "off"}` (`-nome`) or `{"kind": "on", "nni_rounds": i32, "spr_rounds": i32, "spr_length": i32 <= 1000}`                                                 | `on` (`nni_rounds`: `4 * log2(N)`, `spr_rounds`: 2, `spr_length`: 10)                                                                                                                              |
| `slow_nni`            | `true` or `false` (`-slownni`)                                                                                                                                   | `false`                                                                                                                                                                                            |
| `maximum_likelihood`  | `{"kind": "off"}` (`-noml`), `{"kind": "lengths"}` (`-mllen`), or `{"kind": "nni", "rounds": i32, "accuracy": 1..2147483647}`                                    | `nni` (`rounds`: `2 * log2(N)`, `accuracy`: 1). `off` retains minimum-evolution branch lengths                                                                                                     |
| `threads_mode`        | `deterministic` (`-threads-mode 1`), `fast` (`-threads-mode 0`)                                                                                                  | `deterministic`. `fast` can vary across reruns                                                                                                                                                     |
| `threads_level`       | Integer 0 to 4 (`-threads-level`)                                                                                                                                | `3`. No effect with 1 thread; level 4 runs SPR moves like level 3                                                                                                                                  |
| `partitioning_window` | Integer 10 to 2,147,483,647 (`-threads-ptw`)                                                                                                                     | `50`. No effect with 1 thread                                                                                                                                                                      |
| `exp`                 | `libm-double` (0), `libm-single` (1), `fast-2` (2), `fast-3` (3) (`-fastexp`)                                                                                    | `libm-double`. `fast-2` and `fast-3` lack range clamping                                                                                                                                           |

#### Reproducibility and seeds

The seed of `--seed` drives the build (except `veryfasttree`, which does not use a seed when support values are omitted). Seeds inside a library's native range pass unchanged (`cmaple`: full 64-bit unsigned integer; `raxml8`: 1 to `2^63 - 1`; `raxml-ng` and `iqtree`: 0 to `2^31 - 1`; `fasttree`: 0 to `2^30 - 1`); seeds outside the range are mapped into it and recorded as `library_seed` in `tree_build`.

- **`native-parsimony`, `native-nj`, `cmaple`**: the same input, parameters, seed, and number of `--jobs` give the same tree. Another thread count can change the tree
- **`raxml8`, `raxml-ng`, `veryfasttree` (`threads_mode: "deterministic"`)**: the same input, parameters, seed, number of `--jobs`, target, and CPU kernel (and C library for `raxml-ng`) give the same tree. Another thread count can change the tree
- **`iqtree`, `fasttree` (more than 1 thread), `veryfasttree` (`threads_mode: "fast"`)**: can give another tree on a rerun (`fasttree` with 1 thread repeats for the same input, parameters, and seed)

### Outputs

`--output-inferred-tree-nwk <path>` writes the built tree in Newick format, with the branch lengths of the method, as soon as the build ends, before the command changes it. `--output-all` writes it as `<command>.inferred.nwk`. The flag requires `--build-tree`.

The node data of `timetree`, `ancestral`, and `optimize` (`--output-node-data`) holds a `tree_build` entry with the method, its resolved parameters, the preset, the library version, the seed (and `library_seed` when mapped), and the number of threads. Every build also logs the same record.

### From TreeTime 0.x

TreeTime 0.x built a tree with the first external program among IQ-TREE, FastTree, and RAxML that it found, whenever `--tree` was missing. TreeTime 1 builds the tree only when asked, with `--build-tree` or `treetime build`, and without an external program; a missing `--tree` without `--build-tree` is an error that names `--build-tree`. To reproduce the RAxML 8 settings of TreeTime 0.x and `augur tree --method raxml` (`-f d -m GTRCAT -c 25 -p 235813`), use `--tree-builder raxml8 --seed 235813`.

## `build`

`treetime build` builds a tree from one or more alignments with the method of `--tree-builder` and writes it with the
tree outputs (`--output-tree-nwk`, `--output-all`). It keeps the root and the branch lengths that the method returns.

## `ancestral`

`ancestral` is a very fundamental workflow.
It requires sequence information and a tree and infers ancestral sequences for internal nodes on the tree and optionally
missing parts of sequence.

#### Inputs:

- ...

#### Steps:

- infer ancestral sequences
  - backward graph traversal, during which ...
  - calculate roots ...
  - forward graph traversal, during which ...

### Outputs:

- trees with internal nodes labeled
- inferred sequences

## `clock`

`clock` requires date information and does not require sequence information.
v0 needs sequence information with the flag `--covariation`, which runs a more complicated algorithm that tries to
estimate a clock model while accounting for shared ancestry of samples.
In practice, that algorithm has not been very useful, and v1 removed it: the regression is ordinary least squares.

#### Inputs:

- ...

#### Steps:

- (optional): run clock-filter to label/exclude tips that are outliers
- (v0 only, with `--covariation`): run a single iteration timetree analysis
- reroot the tree using `TreeTime.reroot`
- estimate clock model using `TreeTime.get_clock_model`

#### Outputs:

- rerooted tree
- table with dates and root-to-tip distances
- plot of root-to-tip distances vs time

## `timetree`

TreeTime 0.x runs this command when the command line names no subcommand.
It estimates a time tree and requires a tree (v0 can also infer the tree from an alignment).
It also requires either an alignment or the user to specify the sequence length.
This is needed for the probabilistic evolution models that determine how much a branch in the tree can be compressed and
stretched.
Much of the complexity of this workflow is hidden in the `TreeTime.run` function that goes through multiple iterations
of time tree estimation, rerooting, sequence inference, and so forth.
This complexity should be disentangled and made more explicit.

#### Inputs:

- ...

#### Steps

- `TreeTime.run` which under the hood does
  - initial iteration:
    - optimize the tree unless using the input branch length, otherwise infer ancestral sequences if an alignment is provided, remove unsupported branches.
    - (optional) reroot and clock filter. This is happening with the
    - `make_time_tree`: calculate branch length models either via inferring ancestral sequences (if sequences are provided) or using the branch length of the input tree and the sequence length
    - `make_time_tree`: infer initial time tree
  - subsequent iterations:
    - one initial reroot
    - optional step: coalescent models (most costly version only done in last iteration).
    - optional step: polytomy resolution
    - reinfer time tree and ancestral sequences
  - finally: evaluate rate variation and determine confidence intervals
- Happy path:
  - `infer_ancestral_sequences`
  - `reroot`
  - `make_time_tree`

#### Outputs:

- rerooted time tree
- plot of time tree
- table with dates and root-to-tip distances
- plot of root-to-tip distances vs time
- (optional): coalescent models
- molecular clock parameters

## `mugration`

This step is essentially a wrapper around `infer_ancestral_sequences` that pretends that traits like host species (pig,
chicken, etc) can be treated like sequence characters (A,C,G,T).
It assigns to each sample (tip in the tree) a sequence of length 1 with an alphabet that codes for the discrete traits.
These are often geographic locations and the name is a mash-up of "migration" and "mutation".

#### Inputs:

- ...

#### Steps

- coding of the discrete traits as one-character alphabet
- ancestral inference via the `reconstruct_discrete_traits` wrapper. This does some magic with GTR model inference that
  tries to counter sampling biases and basically inflates the rate at which characters change.

#### Outputs:

- ...

## `homoplasy`

Another wrapper around ancestral reconstruction.
It reconstructs ancestral sequences like `ancestral`, maps the mutations to the branches, and counts how often every
mutation and every site recurs across branches. It compares the number of mutations per site with a Poisson
distribution of the same mean to detect sites that are mutated suspiciously often.

#### Inputs:

- tree (`--tree`) and alignment (`--alignment`)
- the reconstruction flags of `ancestral` (`--method-anc`, `--model`, `--representation`, `--gap-fill`)
- `--const`: constant sites that the alignment leaves out
- `--rescale`: factor for the branch lengths of the tree
- `--drms`: table of drug resistance mutations that annotates the report

#### Steps:

- ancestral reconstruction and mapping of the mutations to branches
- sorting of the mutations into substitutions between determined states, changes involving ambiguous characters, and
  insertions and deletions
- multiplicity histograms, site hit histogram with the Poisson comparison, and ranked lists of recurrent mutations;
  with `--detailed`, also the terminal branches and the samples that carry recurrent mutations

#### Outputs:

- statistics JSON (`homoplasy.stats.json`) and text report (`homoplasy.report.txt`); the report is also logged at info
  level (`-v`)
- tree outputs with the branch mutations (`homoplasy.nwk`, `homoplasy.nexus`, and the other tree formats)
