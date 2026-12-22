# Model and layout checks run after the tree search

Before the tree build, `timetree` reads the date rows (it pairs them with tree nodes after the build), `ancestral` reads its `--model-file` (`fn run_ancestral_reconstruction()` in `packages/app-commands/src/commands/ancestral/run.rs`), and the partition rules given with `--partitions` are parsed with the command-line arguments (`fn parse_partitions_value()` in `packages/app-commands/src/commands/shared/alignment_shorthands.rs`).

The partition rules are resolved only after the tree exists: the annotation files of the rules are read, the CDS names are checked against them, the sites are resolved against the alignment lengths, and the partition plans of a model file are made. The commands pair them with the tree and the sequences: `fn SequenceInputs.read_partitions()` in `packages/app-commands/src/commands/shared/sequence_inputs.rs`, called after `fn read_tree_and_records()` in `timetree`, `ancestral`, and `optimize`. `homoplasy` takes no partition rules: its alignment items have only `path` and `name`.

> [!IMPORTANT]
> **Investigation required.** List each input of `timetree`, `ancestral`, and `optimize` that a run with `--build-tree` reads after the build, and check which of them can be resolved and checked without the tree (CDS names against the annotation, the sites against the alignment lengths, the plans of a model file) before the build starts.

## Impact

A partition rule that names a missing CDS, an unreadable annotation, or a model file whose partitions do not fit the alignments fails only after the tree search, which takes minutes to hours on large data.

For [kb/proposals/partitioned-native-tree-building.md](../proposals/partitioned-native-tree-building.md), validate graph-independent rules, annotations, model assignments and sharing groups as soon as the length is known. Test that an invalid plan fails before placement or inferred-tree output and that a valid plan emits each warning once.
