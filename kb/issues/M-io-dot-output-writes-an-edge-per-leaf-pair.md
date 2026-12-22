# DOT output writes an invisible edge for every pair of leaves

`print_fake_edges()` writes an invisible edge for every ordered pair of roots and of leaves, to keep them in one row ([packages/treetime-io/src/graphviz.rs#L131-L150](../../packages/treetime-io/src/graphviz.rs#L131-L150), called at [#L69](../../packages/treetime-io/src/graphviz.rs#L69) and [#L81](../../packages/treetime-io/src/graphviz.rs#L81)). 2000 leaves give 4 million lines.

Required behavior: stop writing these edges. Delete `print_fake_edges()` and its weight constants, and remove these edges from the expected text in `packages/treetime-io/src/__tests__/test_graphviz.rs`.
