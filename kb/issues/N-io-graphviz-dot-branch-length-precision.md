# The display precision of Graphviz DOT edge labels is not chosen

> [!IMPORTANT]
> **Decision required.** The DOT writer labels each edge with its branch length at 3 significant digits. Choose whether the labels keep 3 significant digits or use another display precision, for example 6 significant digits as ETE writes by default. The choice is independent of the precision of the Newick and Nexus outputs ([kb/decisions/tree-files-write-full-precision-branch-lengths.md](../decisions/tree-files-write-full-precision-branch-lengths.md)).

`fn print_edges()` ([packages/treetime-io/src/graphviz.rs](../../packages/treetime-io/src/graphviz.rs)) writes the `xlabel` of each edge with `float_to_significant_digits(weight, DOT_LABEL_SIGNIFICANT_DIGITS)`, where `DOT_LABEL_SIGNIFICANT_DIGITS = 3`, and the `weight` attribute, which Graphviz uses for the layout only, at full precision. The labels do not follow `--branch-length-digits`, because DOT output is for viewing, and full-precision labels such as `0.00123456789012345` on every edge make a graph hard to read. With 3 digits, close branch lengths can show the same label.

## Locations

- `packages/treetime-io/src/graphviz.rs`: `const DOT_LABEL_SIGNIFICANT_DIGITS`, `fn print_edges()`
- Test: `packages/treetime-io/src/__tests__/test_graphviz.rs`, which checks the label `0.00123` of an edge of length `0.00123456789012345` in the whole expected DOT text

## Proposed implementation plan

The plan holds for any approved number of digits `N`.

1. Set `DOT_LABEL_SIGNIFICANT_DIGITS` to `N`
2. Change the expected label in `test_graphviz.rs` to the value rounded to `N` significant digits by hand
3. Validate: `just lint-rs`, `just test-rs -E 'package(treetime-io)'`
