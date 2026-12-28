# Clock Inference

## Clock Regression

- [x] Backward regression pass
  - [x] Leaf contribution (date + divergence)
  - [x] Outlier leaf contribution path
  - [x] Internal node aggregation
  - [x] Root assignment
- [x] Forward regression pass for reroot search
- [x] The fit stops if the determinant, rate or intercept is not finite
- [x] Ordinary least squares with unit tip weights (v0 splits a tip's unit variance along a terminal branch; see [kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))
- [ ] Covariation mode (`--covariation`, `--tip-slack`, variance parameters): removed in v1 ([kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))
- [ ] Rate and root-date standard deviations in `clock` output (v0: `--covariation`): see [kb/issues/M-clock-command-reports-no-rate-uncertainty.md](../issues/M-clock-command-reports-no-rate-uncertainty.md)

## Rerooting

- [x] Exact least-squares root position on every edge (v0: grid and bounded Brent per edge; see [kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))
- [/] Reroot rejects candidates with non-positive inferred clock rate, unless `--allow-negative-rate` is set; the search can miss a root with a positive rate inside an edge ([kb/issues/M-clock-root-search-misses-positive-rate-roots-inside-an-edge.md](../issues/M-clock-root-search-misses-positive-rate-roots-inside-an-edge.md))
- [x] `--keep-root` (disable rerooting; v0 still reroots in its clock filter, see [kb/v0-errata/clock-keep-root-ignored-by-clock-filter.md](../v0-errata/clock-keep-root-ignored-by-clock-filter.md))

## Reroot Modes (5 modes)

- [x] Least-squares (minimize RTT regression residuals)
- [x] Min-dev (fixed-zero-rate least squares; minimize RTT variance independently of sampling-date values; see [kb/v0-errata/clock-min-dev-fixed-slope-score.md](../v0-errata/clock-min-dev-fixed-slope-score.md))
- [x] Oldest (root at the middle of the unrooted branch above the oldest dated tip)
- [x] Tip/MRCA mode (`--outgroup`; root at the middle of the unrooted branch above the MRCA, [kb/decisions/reroot-named-node-at-unrooted-branch-middle.md](../decisions/reroot-named-node-at-unrooted-branch-middle.md))
- [x] `--reroot=midpoint` (middle of the longest tip-to-tip path, as `augur refine --root mid_point`; new in v1)
- [x] Date-free methods (min-dev, `--outgroup`, midpoint) root once, before the first clock fit, and count every tip ([kb/decisions/reroot-date-free-methods-root-once.md](../decisions/reroot-date-free-methods-root-once.md))

## Edge Split Optimization

- [x] Closed-form optimum of the quadratic score on each edge
- [ ] Configurable 1D optimizers (`--branch-split-*`): removed in v1, the optimum is exact ([kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))

## Edge Operations for Rerooting

- [x] Snap to the nearer endpoint for least-squares and min-dev (split fraction below $10^{-5}$ or above $1 - 10^{-5}$, as v0); the other methods place the root exactly (`enum Placement`)
- [x] Edge split (create new node at split point)
- [x] Invert every edge on path to new root
- [x] Edge merge (remove trivial nodes, remove an undated old root when it becomes trivial; a dated old root stays)

## Clock Filtering

- [x] `--clock-filter` takes a finite, non-negative threshold in `clock` and `timetree`. Zero disables the filter
- [x] Divergence assignment (root-to-tip accumulation)
- [x] IQD calculation (Q3-Q1), quartiles by the linear rule of `np.percentile` (fractional index q (n - 1))
- [x] Outlier marking (threshold \* IQD)
- [x] Leaves whose parent is a root are never marked (v0 `node.up.up is not None`)
- [ ] Local clock filter method (`--clock-filter-method=local` in v0, [kb/algo/unimplemented.md](../algo/unimplemented.md#local-outlier-filter))
- [ ] Outliers table (v0 `outliers.tsv`); the regression table marks the outliers
- [x] `--prune-filtered-tips` removes the flagged tips before the final clock fit, except the tips of `--keep-tips` and `--keep-tips-file` (v0 `clock --prune-outliers`, which the CLI reads as `--prune-filtered-tips`)
- [x] `--prune-undated-tips` removes the tips without a usable date before the final clock fit, except the tips of `--keep-tips` and `--keep-tips-file` (v1 only)

## Clock Model Output

- [x] Rate, intercept, chisq, R-value
- [ ] Regression covariance: not reported; the regression treats tips as independent ([kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))
- [x] Rerooted Newick tree (plain node names; v0 fuses input support into them, see [kb/v0-errata/clock-newick-support-fused-into-node-names.md](../v0-errata/clock-newick-support-fused-into-node-names.md))
- [x] Graph JSON and Graphviz DOT
- [x] Clock model JSON
- [x] Regression table (`--output-rtt`, `clock.rtt.tsv`: all nodes, with predicted date, clock deviation as observed minus predicted root-to-tip distance, outlier state; v0 `rtt.csv`)
- [x] SVG, PNG, and PDF RTT charts
- [x] Terminal chart printing on TTY

## CLI Options

- `--clock-rate` is a flag of `timetree` only, as in v0
- [x] `--allow-negative-rate`
- [x] `--allow-missing-branch-lengths` counts missing lengths as zero and lists the edges in a warning. By default, `clock` rejects missing lengths. It always rejects negative lengths
- [ ] `--tip-slack`, `--covariation`, `--sequence-length`: removed in v1; the CLI stops at `--tip-slack` and `--covariation` with a message, and drops `--sequence-length` with its value ([kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))
- [x] `--reroot` / `--outgroup` / `--keep-root`
- [ ] `--aln`, `--gtr`, `--gtr-params`, `--vcf-reference`, `--branch-length-mode`, `--method-anc`, `--prune-short`: removed in v1, because the regression uses the branch lengths of the input tree and v0 reads the alignment only for `--covariation` ([kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md)). The CLI drops the 0.x `--aln` with its value and stops at `--vcf-reference` with a message
- [ ] `--seed` (not accepted: clock has no random step; see [kb/decisions/cli-seed-on-commands-with-random-steps.md](../decisions/cli-seed-on-commands-with-random-steps.md))
- `--tree` is required, as in v0; `treetime build` builds a tree from an alignment first ([kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md))
