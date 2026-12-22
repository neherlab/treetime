# Auspice output lacks an independent Augur golden master

No test compares a TreeTime Auspice JSON document, or the numbers in it, with output of a pinned Augur revision. The tests of the Auspice writer check schemas, colorings, and hand-written number examples, and the output-generating tests read output of the same code, so they cannot serve as an independent oracle.

## Number formatting

`pub(crate) fn format_number()` [packages/app-output/src/auspice.rs#L381-L395](../../packages/app-output/src/auspice.rs#L381-L395) reimplements Augur's significant-digit behavior (`export_v2.format_number`) for divergence and for numeric dates and their confidence intervals. `fn finite_number()` and `fn date_confidence()` pass the fractional precision 6 for divergence and 3 for dates [packages/app-output/src/auspice.rs#L211-L224](../../packages/app-output/src/auspice.rs#L211-L224) [packages/app-output/src/auspice.rs#L354-L367](../../packages/app-output/src/auspice.rs#L354-L367). Trait probabilities and trait entropy are written at full precision by decision ([kb/decisions/trait-probabilities-written-at-full-precision.md](../decisions/trait-probabilities-written-at-full-precision.md)). Its unit tests in [`packages/app-output/src/__tests__/test_tree_output.rs`](../../packages/app-output/src/__tests__/test_tree_output.rs) use hand-written expected values attributed to Augur; they do not capture output from a pinned Augur revision.

This leaves the boundary behavior unverified for negative values, powers of ten, values that cross an integer-digit boundary after rounding, very small magnitudes, and ties where Python and Rust formatting can differ. Equivalent significant-digit formatting already exists in `treetime-utils`: `float_to_significant_digits()` [packages/treetime-utils/src/fmt/float.rs#L30](../../packages/treetime-utils/src/fmt/float.rs#L30).

## Whole document

The Auspice writer already emits typed nucleotide mutations, genome annotations from the root sequence and the CDS annotations, the `entropy` panel [packages/app-output/src/auspice.rs#L105-L113](../../packages/app-output/src/auspice.rs#L105-L113) [packages/app-output/src/auspice.rs#L164-L205](../../packages/app-output/src/auspice.rs#L164-L205), and `num_date` with its confidence interval for each node [packages/app-output/src/auspice.rs#L207-L268](../../packages/app-output/src/auspice.rs#L207-L268). Whether the complete document, with annotations, panels, mutations, and dates, matches what Augur writes for the same inputs is not checked.

Two Auspice gaps have their own issues: branch support ([M-io-branch-support-dropped-from-outputs.md](M-io-branch-support-dropped-from-outputs.md)) and the `confidence` and `bad_branch` attributes of `ancestral` ([N-ancestral-auspice-missing-v0-attributes-and-default.md](N-ancestral-auspice-missing-v0-attributes-and-default.md)).

## Recommendation

- Use `float_to_significant_digits()` as the only Rust implementation of the formatting. For finite nonzero $n$, let $d = \lfloor \log_{10}(\lfloor |n| \rfloor) \rfloor + 1$ when $|n| \ge 1$ and $d = 0$ otherwise. With the fractional precision $p$, Augur requests $s = d + p$ total significant digits: format with `float_to_significant_digits(n, s)`, parse the string back to `f64`, and let the Auspice serializer write the number. This matches Augur's `float(f"{n:.{s}g}")`
- Capture representative and boundary values, and a whole document for a small dataset, by running a pinned Augur revision in the project's trusted reference environment; never derive expected values from v1 output

## Validation

- Negative values, zero, powers of ten, integer-digit boundaries before and after rounding, tiny magnitudes, ties, and non-finite input match the captured Augur values exactly, as text and as numbers
- A whole-document golden master of the Auspice JSON for a small dataset, with and without genome annotations
- Auspice substitution, insertion, and deletion cases for the verified mutation mappings

## Related KB items

- [kb/decisions/multi-format-tree-io.md](../decisions/multi-format-tree-io.md)
- [kb/proposals/output-format-selection.md](../proposals/output-format-selection.md)
- [kb/reports/augur-node-data-json.md](../reports/augur-node-data-json.md)

## Proposed implementation plan

1. Clone Augur into `.repos/augur` at a pinned revision. Write `packages/app-output/src/__tests__/__fixtures__/gm_auspice_capture` that imports `augur.export_v2.format_number` and writes `gm_auspice_inputs.json` (the boundary values of Validation, with precisions 3 and 6) and `gm_auspice_outputs.json` (the `repr` text and the float). Run it in the trusted reference environment of the container.
2. Rewrite `fn format_number()` on top of `float_to_significant_digits()` as the Recommendation states, and remove its own digit logic.
3. Add `test_gm_auspice_format_number.rs` (rstest over the captured cases, exact text and exact `f64` equality; oracle: pinned Augur).
4. Whole document: extend the capture to run `augur ancestral`, `augur refine`, and `augur export v2` on `data/zika/20` with the same tree and alignment as a TreeTime run, and add `test_gm_auspice_document.rs` that compares the TreeTime Auspice JSON with Augur's after a documented normalization (key order, `meta.updated`, version strings, and the approved differences in `kb/decisions/`). Scope cases with and without genome annotations.

Validation: `just lint-rs`, `just test-rs`; see red by changing one captured digit.
