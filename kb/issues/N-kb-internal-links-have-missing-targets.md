# Knowledge base contains internal links with missing targets

A scan on 2026-12-17 found 54 relative Markdown links to missing files across eight reports in `kb/`, excluding `kb/_raw/`. The missing targets prevent readers and automated checks from following the KB's evidence graph. Most of them point to source files that moved during refactors.

## Removed flat `packages/treetime/src/partition/` modules

The partition code moved into the `fitch/`, `marginal/`, `optimize/`, and `storage/` subdirectories. Links to the old flat files remain in:

- `kb/reports/iterative-tree-refinement/3-tree-likelihood.md`: `marginal_helpers.rs`, `marginal_passes.rs`
- `kb/reports/iterative-tree-refinement/4-ancestral-reconstruction.md`: `marginal_passes.rs`
- `kb/reports/sparse-subs-accessors.md`: `marginal_passes.rs`, `marginal_sparse.rs`, `optimize_sparse.rs`, `sparse.rs`
- `kb/reports/stochastic.simulation.md`: `marginal_core.rs`, `marginal_discrete.rs`

## Other removed source files

- `kb/reports/optimization-methods/7-audit.md`: `packages/treetime/src/coalescent/optimize_tc.rs`
- `kb/reports/sparse-subs-accessors.md`: `packages/treetime/src/payload/ancestral.rs`
- `kb/reports/stochastic.simulation.md`: `packages/treetime/src/coalescent/edge_data.rs`, `packages/treetime/src/coalescent/events.rs`, `packages/treetime/src/coalescent/integration.rs`
- `kb/reports/sparse-subs-accessors.md` and `kb/reports/iterative-tree-refinement/4-ancestral-reconstruction.md` reference `packages/treetime/src/ancestral/fitch.rs`
- `kb/reports/codon-aware-ancestral-reconstruction.md` and `kb/reports/feat-aln.md` reference `packages/treetime-io/src/gff.rs`
- `kb/reports/dense-openblas-profiling.md`: `dev/dev`. The script no longer exists, so the report's `./dev/dev bp`, `br`, and `t` commands are stale as well

## Fix

- Trace moved source files with Git history and update links to their current tracked locations and relevant line anchors
- Replace links to removed scripts with stable reproduction instructions or tracked evidence
- Preserve the scientific and design meaning of each surrounding paragraph

## Validation

- A repository-wide Markdown target check confirms that every tracked relative link target exists. The check must parse link destinations in angle brackets as a whole, because DOI URLs such as `<https://doi.org/10.1016/0304-4149(82)...>` contain parentheses
