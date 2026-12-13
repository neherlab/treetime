# Features of tree building beyond the request await a review

The initial request for in-process tree building asked for five methods (`native-parsimony`, `native-nj`, `cmaple`, `iqtree`, `fasttree`) in the CLI, the web app, and the desktop app, with library threads, and three further library methods (`raxml-ng`, `raxml8`, `veryfasttree`) share the same surfaces. The implementation added the features below, which the user has not yet decided to keep or remove. Their descriptions, costs, and the effect of a removal are in [kb/proposals/tree-building-added-features.md](../proposals/tree-building-added-features.md).

> [!IMPORTANT]
> **Decision required.** For each feature, keep it or remove it: presets and method options (`--tree-builder-params`), the built-tree output and the `tree_build` record, the web memory warning, the out-of-memory message, the method list of the apps, the root rule (`--keep-root` with `--build-tree`), and the `treetime build` command.
