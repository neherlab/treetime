# Segment graphs with partition schemes are untested in optimize and timetree

The only test that combines segment graphs with partition schemes is the `ancestral` pipeline test [packages/treetime/src/ancestral/**tests**/test_pipeline_segment_graph.rs#L70-L76](../../packages/treetime/src/ancestral/__tests__/test_pipeline_segment_graph.rs#L70-L76) (dense and sparse marginal with odd and even partitions, also with Fitch). `optimize --segment-trees` and `timetree --segment-trees` have one test each, with one partition per segment: [packages/app-commands/src/commands/optimize/**tests**/test_segment_trees.rs](../../packages/app-commands/src/commands/optimize/__tests__/test_segment_trees.rs) and [packages/app-commands/src/commands/timetree/**tests**/test_segment_trees.rs](../../packages/app-commands/src/commands/timetree/__tests__/test_segment_trees.rs). No test runs `--shared-params` with segment trees.

The branch-length fits of `optimize` and `timetree` run the partition code on the graph, where a partition sees only the edges of its segment, so they can hold defects that the one-tree tests do not reach. An earlier `ancestral` test on the graph found such a crash, in code that has since been removed (commit `63aa76246`).

## Validation

- `optimize`: with every edge shared by all segments, the fitted lengths equal those of the multi-partition run on the one tree, for partition schemes and `--shared-params` (the oracle of the existing uniform-rate test in [packages/treetime/src/optimize/**tests**/test_pipeline_segment_graph.rs](../../packages/treetime/src/optimize/__tests__/test_pipeline_segment_graph.rs))
- `timetree`: the same graph with partition schemes dates every node, and the dates equal those of the tree run
