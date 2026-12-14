# Native tree building cannot carry partitioned observations into refinement

[SequenceInputs](../../packages/app-commands/src/commands/shared/sequence_inputs.rs) rejects partition rules with `--build-tree` and rejects multiple partitions from a model document. [Standalone build](../../packages/app-commands/src/commands/build/args.rs) reduces alignment items to paths. The [split path](../../packages/treetime/src/partition/split.rs) retains compressed samples only for a whole alignment.

Implement the [partitioned native tree building proposal](../proposals/partitioned-native-tree-building.md) in order. Resolve fixed layouts before search, initialise sparse leaf observations as records arrive, score one shared placement by summed parsimony and pass the same observations to partitioned Fitch construction. Enable supported command inputs once the handoff works.

Verify target and topology equivalence under column regrouping, compare the streamed analysis with a supplied-tree run and show that a controlled rate contrast can reverse a likelihood tie. Record release timings and peak memory for the identity and split paths.
