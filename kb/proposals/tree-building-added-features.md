# Tree building: added features and performance work

The initial request for in-process tree building asked for five methods (`native-parsimony`, `native-nj`, `cmaple`, `iqtree`, `fasttree`) in the CLI, the web app, and the desktop app, with library threads, and three further library methods (`raxml-ng`, `raxml8`, `veryfasttree`) were selected in [tree-builder-next-methods.md](tree-builder-next-methods.md) on the same surfaces. The implementation added the features below. Each section says what the feature does, how it is used, why it exists, what it costs at run time, and what changes without it. The decision for each feature is open in [kb/issues/N-build-added-features-await-review.md](../issues/N-build-added-features-await-review.md). The performance work at the end lists the measured or suspected costs of the tree-building path.

## Added features

### Presets and method options

`--tree-builder-params` (config key `tree_builder_params`, a field editor in the web and desktop form) sets the options of the named method on top of a preset, for example `--tree-builder iqtree --tree-builder-params '{"iqtree": {"preset": "thorough", "initial_trees": 20}}'`.

- IQ-TREE presets `fast` (the search of v0 and `augur tree` with GTR), `thorough` (10 start trees, 4 iterations, the Nextstrain SARS-CoV-2 settings), and `full` (IQ-TREE's defaults with GTR); fields `model`, `initial_trees`, `stop`, `model_epsilon`, `polytomies`
- FastTree: `model`, rate categories, `gamma`; support values stay off (`-nosupport` is fixed). CMAPLE: `model`. Native methods: search fields such as `order`, `spr_rounds`, `rebuild_radius`
- RAxML-NG (`default` and `fast` presets), RAxML 8 (`default` preset running the `-f d -m GTRCAT -c 25` search and model flags of `augur tree` and TreeTime 0.x with the run's `--seed`), and VeryFastTree (`default` preset in double precision): expose their DNA model, search, precision, and thread options directly; support values stay off
- A wrong type, a value out of range, an unknown key, or the options of another method stop with exit status 2 and the field path

Cost: none at run time. Without it, each method runs one fixed setting (IQ-TREE `fast`), with no model choice and no search effort. The library methods expose only this subset of their options: no IQ-TREE ModelFinder or bootstrap, no branch support values.

### Built-tree output and build record

`--output-inferred-tree-nwk <path>` saves the built tree from `timetree`, `ancestral`, `homoplasy`, and `optimize`; `--output-all` writes it as `<command>.inferred.nwk`. The node data of `timetree`, `ancestral`, and `optimize` and the log hold a `tree_build` record: method, resolved options, preset, library version, seed (and the derived seed of a library that takes only smaller values), and thread count.

Cost: one Newick write when requested and one JSON line. Without it, the analysis commands do not save the tree (`treetime build` first does), and no output says how the tree was made.

### Web memory warning

A banner "A tree build can run out of browser memory" in the web form whenever a draft or run builds a tree, with "Never show again", a per-scope dismissal, a command-palette command that turns it on again, and the preference `show_web_build_memory_warning`. It estimates no size: a build of 20 sequences shows it too. The desktop app and the CLI show nothing.

Cost: none at run time. Without it, a large web build gets no hint before it runs; the out-of-memory message below still explains a failure.

### Out-of-memory message

A web run that runs out of memory ends with "TreeTime ran out of browser memory while allocating 4.0 GB. The TreeTime CLI and the desktop app have no browser memory limit.", with the raw line as its cause. It matches Rust's allocation message only ([kb/issues/N-web2-out-of-memory-message-unverified-in-the-modules.md](../issues/N-web2-out-of-memory-message-unverified-in-the-modules.md)).

Cost: none; it runs only on failure. Without it, the run shows the raw line, such as `memory allocation of 4294967296 bytes failed`.

### Method list of the apps

`/api/version` lists the methods of the build, and the form offers only those; a saved method that the build lacks shows as disabled "(unavailable)". Official builds carry all eight (`dev/prebuilt-libs-check`); a source build without the archives carries only the native methods ([kb/issues/N-build-source-builds-without-archives-offer-fewer-methods.md](../issues/N-build-source-builds-without-archives-offer-fewer-methods.md)).

Cost: none. Without it, the form lists all eight, and a missing one fails at the start of the run.

### Root rule

A built tree keeps the root that the method returns, which carries no information for unrooted methods; `timetree` reroots it. `--keep-root` with `--build-tree` stops with exit status 2, because it would date that root.

Cost: none. Without it, `timetree --keep-root` dates the arbitrary root of the method.

### The `treetime build` command

`treetime build --alignment aln.fasta --tree-builder iqtree -O out/` builds a tree and writes it in Newick, Nexus, Auspice, MAT, and graph formats; it is also a step of the pipeline command.

Cost: the build only. Without it, trees exist only inside the analysis commands with `--build-tree`, and no command gives the tree alone for other tools.

## Performance work

> [!IMPORTANT]
> **Investigation required.** Verify the costs below for the current libraries, inputs and thread settings.

| Work                                                     | Measured or expected cost                                                                                               | Issue                                                                                                                                              |
| -------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| IQ-TREE in process keeps identical sequences             | Not measured; `fast` takes about 15 min on `sc2/5100` with 8 threads                                                    | [kb/issues/N-build-iqtree-library-keeps-identical-sequences-in-search.md](../issues/N-build-iqtree-library-keeps-identical-sequences-in-search.md) |
| Library archives built for x86-64-v2 without AVX2        | RAxML 8 measured 1.29x faster with AVX2 on `flu/h3n2/500`; FastTree ran longer than 30 min on `sc2/5100` with 8 threads | [kb/issues/N-build-library-archives-built-without-avx2.md](../issues/N-build-library-archives-built-without-avx2.md)                               |
| Three to four copies of the alignment in a library build | Estimated limit of about 33,000 SARS-CoV-2 genomes in a web library build                                                             | [kb/issues/N-build-library-and-multi-file-builds-buffer-the-alignment.md](../issues/N-build-library-and-multi-file-builds-buffer-the-alignment.md)                               |
| Native refinement on one thread                          | 54 s on `sc2/5100`, 40 s on `mpox/clade-ii/2000` with 20 threads; local rebuilds dominate                               | [kb/issues/N-build-local-rebuild-slow-with-state-sets.md](../issues/N-build-local-rebuild-slow-with-state-sets.md)                                 |
| Web thread pool of twice the job count for every job     | 17 web workers at the default of 8 jobs                                                                                 | [kb/issues/N-web2-thread-pool-started-for-every-job.md](../issues/N-web2-thread-pool-started-for-every-job.md)                                     |
| Full neighbor-joining matrix                             | 8 bytes per pair of samples: 3.2 GB at 20,000 samples                                                                   | [kb/issues/M-build-neighbor-joining-quadratic-memory.md](../issues/M-build-neighbor-joining-quadratic-memory.md)                                   |
| One worker thread for all library builds                 | Concurrent library builds wait for each other                                                                           | [kb/issues/N-build-library-builds-share-one-worker.md](../issues/N-build-library-builds-share-one-worker.md)                                       |
