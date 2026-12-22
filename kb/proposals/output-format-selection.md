# Output format selection for tree-writing commands

The CLI supports a bulk directory, output selection and per-file paths. One `--newick-annotations` value applies to both Newick trees from `timetree`. Divergence trees have Newick and Nexus outputs (`packages/app-output/src/tree_output.rs`).

## Design

Should each tree have independent format options? For example, a user might want the divergence tree as plain Newick and the time tree as annotated Newick, or two versions of one tree.

One option is to treat plain, BEAST and NHX Newick as distinct output slots with separate paths. Nexus also embeds Newick, so its comment style needs a separate choice. Another question is which additional formats can represent the divergence tree without changing the meaning of its branch lengths.

[kb/issues/M-io-newick-annotation-style-shared-across-tree-outputs.md](../issues/M-io-newick-annotation-style-shared-across-tree-outputs.md)
