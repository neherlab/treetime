# Some inputs are read only after the tree build

`timetree` reads and checks its dates before the tree build. The partition rules of `--partition` and the model inputs of the sequence model are read after the tree exists, because the commands pair them with the tree and the sequences (`fn SequenceInputs.read_partitions()` in `packages/app-commands/src/commands/shared/sequence_inputs.rs`, called after `fn read_tree_and_records()` in `timetree`, `ancestral`, `homoplasy`, and `optimize`).

> [!IMPORTANT]
> **Investigation required.** List each input of the four commands that a run with `--build-tree` reads after the build, and check which of them can be parsed and checked without the tree (rule syntax, CDS names against the annotation, a model file) before the build starts.

## Impact

A malformed partition rule or model file fails only after the tree search, which takes minutes to hours on large data.
