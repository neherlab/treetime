# KB line anchors into `gtr/gtr.rs` point to moved lines

Several KB files link to line anchors of [`packages/treetime/src/gtr/gtr.rs`](../../packages/treetime/src/gtr/gtr.rs) (`gtr.rs#L<n>`). Some of these anchors were already off before the round-off eigenvalue rule of `fn rate_matrix_eigenvalues()`, and that change moved the lines of the file again: an import below line 9, a statement below line 240, and the six-line eigenvalue rule below line 249. An anchor that was correct before then points 1 line (lines 10 to 240), 2 lines (241 to 249), or 8 lines (250 and later) above its code, so a reader lands on the wrong function or statement.

Files with anchors into `gtr.rs`:

- `kb/algo/gtr.md`
- `kb/decisions/optimize-model-aware-zero-branch-shortcut.md`
- `kb/issues/N-ancestral-dense-messages-fill-memory-through-first-touch-page-faults.md`
- `kb/issues/N-core-units-of-measurement-not-tracked.md`
- `kb/issues/N-gtr-api-casing-is-inconsistent.md`
- `kb/issues/N-gtr-small-profile-products-pack-through-openblas.md`
- `kb/reports/stochastic.simulation.md`
- `kb/reports/zero-branch-length-optimization.md`

> [!IMPORTANT]
> **Investigation required.** Not every anchor was correct before the move, so the offsets above do not fix all of them. Compare each anchor with the code that its surrounding sentence names (function, statement, or block), and record which anchors were already stale and since which commit.

## Fix

- Point each anchor to the current lines of the code that its sentence names, and prefer an anchor on the function signature when the sentence names a function

## Validation

- Each `gtr.rs#L<n>` anchor in the KB starts on the line of the code that its sentence names
