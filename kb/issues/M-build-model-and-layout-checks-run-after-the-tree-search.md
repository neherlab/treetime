# Check validation order on the remaining tree build paths

[Built-tree input handling](../../packages/app-commands/src/commands/shared/built_tree.rs) resolves static partition rules and model plans before search for a single streamed native alignment. Multiple alignments and external builders use a separate path. A late failure can waste a full tree search.

> [!IMPORTANT]
> **Investigation required.** Trace graph-independent checks on the fallback paths of `ancestral`, `optimize` and `timetree`. Check unreadable annotations, unknown CDS names, out-of-range columns, incompatible model assignments and sharing groups. Identify which require only labels and lengths.

For each confirmed late check, move it before search when the alignment dimensions become available. Test that invalid inputs fail before placement or inferred-tree output and that valid inputs emit each warning once. Keep tree-dependent checks after construction.
