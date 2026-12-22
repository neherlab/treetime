# Refine node data writes `branch_length` and `clock_length` in years instead of clock distance

When `timetree` infers node times, the augur node data (`--output-node-data`) gives each non-root node a `branch_length` equal to the time length of its parent edge, in years. `fn refine_lengths()` sets `branch_length` and `clock_length` from the same time lengths ([packages/app-output/src/augur_node_data_refine.rs#L87-L112](../../packages/app-output/src/augur_node_data_refine.rs#L87-L112)).

## Reference behavior

- **augur refine**: With the default `--divergence-units mutations-per-site`, Augur copies the TreeTime node attributes. With `--divergence-units mutations`, it replaces `branch_length` and `mutation_length` with mutation counts and leaves `clock_length` unchanged ([augur/refine.py#L380-L437](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/refine.py#L380-L437))
- **TreeTime v0**: in time-tree mode, `clock_length` and `branch_length` are the difference in clock distance between parent and child ([packages/legacy/treetime/treetime/clock_tree.py#L924-L925](../../packages/legacy/treetime/treetime/clock_tree.py#L924-L925)). The distance is elapsed years times the absolute clock rate ([packages/legacy/treetime/treetime/utils.py#L81-L92](../../packages/legacy/treetime/treetime/utils.py#L81-L92)). The independently fitted `mutation_length` need not equal this distance
- **augur export v2**: takes the divergence of each node from `mutation_length` when every node has it, else from `branch_length`, else from the tree ([augur/export_v2.py#L104-L117](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/export_v2.py#L104-L117))

When every node has `mutation_length`, `augur export v2` uses it instead of the value in years. A script or tool that reads `branch_length`, or an export where one node lacks `mutation_length`, gets years in place of divergence. Check the effect of `--divergence-units` on segment trees separately ([M-output-divergence-units-ignored-by-optimize-auspice-and-segment-timetree.md](M-output-divergence-units-ignored-by-optimize-auspice-and-segment-timetree.md)).

## Evidence

A TreeTime v1 pilot in the Nextstrain zika workflow (32 tips of the CI data, nightly `1.0.0-nightly.20261026T130313Z`) measured `branch_length` 0.141 for tip `KU501215` against 0.000106 from augur refine, and converted the values with a script before the downstream steps. The divergence Newick output of `timetree` (`divergence-nwk`) gives the divergence tree, while the node data uses time lengths.

## Fix direction

Compare all three fields with `augur refine` in both divergence units. Include a branch whose fitted mutation length differs from its clock distance and a clock rate other than one. Check the root separately.
