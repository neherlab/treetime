# Native tree building buffers partitioned observations before refinement

[SequenceInputs](../../packages/app-commands/src/commands/shared/sequence_inputs.rs) accepts partition rules and model documents with `--build-tree`. The search uses all the input columns. The analysis then splits the alignment and constructs observations for each partition. [Standalone build](../../packages/app-commands/src/commands/build/args.rs) reduces alignment items to paths. The [split path](../../packages/treetime/src/partition/split.rs) keeps the samples for every partition, but only a sparse partition of the whole alignment builds its Fitch partition from them; every other partition decodes the leaf sequences of its columns.

The proposal [kb/proposals/partitioned-native-tree-building.md](../proposals/partitioned-native-tree-building.md) gives this sequence: resolve fixed layouts before search, initialise sparse leaf observations as records arrive, score one shared placement by summed parsimony and pass the same observations to partitioned Fitch construction.

Verify target and topology equivalence under column regrouping, compare the streamed analysis with a supplied-tree run and show that a controlled rate contrast can reverse a likelihood tie. Record release timings and peak memory for the identity and split paths.
