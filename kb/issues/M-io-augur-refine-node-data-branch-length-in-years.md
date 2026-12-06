# Refine node data writes `branch_length` in years, while augur refine writes divergence

When `timetree` infers node times, the augur node data (`--output-node-data`) gives every node a `branch_length` equal to the time length of its parent edge, in years. `fn refine_lengths()` sets `branch_length` and `clock_length` from the same time lengths ([packages/app-output/src/augur_node_data_refine.rs#L80-L105](../../packages/app-output/src/augur_node_data_refine.rs#L80-L105)).

## Reference behavior

- **augur refine**: `branch_length` holds the divergence of the edge, in substitutions per site with the default `--divergence-units mutations-per-site`, or in mutations with `--divergence-units mutations`. `clock_length` holds the time length in years, and `mutation_length` the divergence ([augur/refine.py#L380-L437](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/refine.py#L380-L437))
- **augur export v2**: takes the divergence of each node from `mutation_length` when every node has it, else from `branch_length`, else from the tree ([augur/export_v2.py#L104-L117](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/export_v2.py#L104-L117))

TreeTime v1 also writes `mutation_length`, so `augur export v2` shows the correct divergence while every node has it. A script or tool that reads `branch_length`, or an export where one node lacks `mutation_length`, gets years in place of divergence.

## Evidence

A TreeTime v1 pilot in the Nextstrain zika workflow (32 tips of the CI data, nightly `1.0.0-nightly.20261026T130313Z`) measured `branch_length` 0.141 for tip `KU501215` against 0.000106 from augur refine, and converted the values with a script before the downstream steps. The divergence Newick output (`divergence-nwk`) that `timetree` writes since then gives the divergence tree, but the node data still uses time lengths.

## Fix direction

Write `branch_length` in the divergence unit that `divergence_units` selects, as augur refine does, and keep the time length in `clock_length`.
