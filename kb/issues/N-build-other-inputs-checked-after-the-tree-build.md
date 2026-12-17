# Validate model and layout inputs before a native tree search

[SequenceInputs](../../packages/app-commands/src/commands/shared/sequence_inputs.rs) rejects explicit partition rules before building. For a model document it derives partition plans from the alignment lengths and checks the partition count in `read_partitions` after the build. A layout error detected there can waste the entire search.

For [partitioned native builds](../proposals/partitioned-native-tree-building.md), validate graph-independent rules, annotations, model assignments and sharing groups as soon as the length is known. Test that an invalid plan fails before placement or inferred-tree output and that a valid plan emits each warning once.

> [!IMPORTANT]
> **Investigation required.** Check the other inputs to `ancestral`, `homoplasy`, `optimize` and `timetree` separately. Identify any validation that still runs after the build without needing a tree.
