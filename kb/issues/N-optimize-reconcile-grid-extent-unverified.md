# `reconcile_zero_boundary` grid extent argument is unverified

> [!IMPORTANT]
> **Investigation required.** No test proves that the grid covers the true mode when the input branch length is uninformative. Build a fixture with the input branch length $100\times$ away from the true mode in each direction, as in step 1 of "Proposed action". The Dinh and Matsen K80 surface already fails the upper direction (see Evidence). Not measured: whether real data produces multimodal edges on `mpox/clade-ii/100`, `dengue/100`, datasets above 200 tips, and fixed `k80`/`hky85` models.

## Problem

`fn reconcile_zero_boundary()` [packages/treetime/src/optimize/zero_boundary.rs#L57-L77](../../packages/treetime/src/optimize/zero_boundary.rs#L57-L77) takes a `start_branch_length` parameter separate from `candidate`. The separation exists because `candidate` may be clamped to $0$ or to a tiny floor like $10^{-12}$ after the inner solver runs, and the grid extent must remain tied to a meaningful scale. `fn optimize_edge()` [packages/treetime/src/optimize/dispatch.rs#L305-L312](../../packages/treetime/src/optimize/dispatch.rs#L305-L312) passes the solver start, computed by `fn start_branch_length()` at [dispatch.rs#L296](../../packages/treetime/src/optimize/dispatch.rs#L296), as the extent: the input branch length, or `one_mutation` or the indel length estimate bounded below by `one_mutation` when the input is zero and the edge needs a positive start.

This choice is correct in the common case: the input branch length is the optimizer's best prior estimate of the true scale. The corner case where the input is uninformative or wildly misleading is not covered:

- Solver start is zero: the grid spans $[0.1 \cdot \text{one\_mutation},\ \max(\text{one\_mutation}, 0.5)]$, which may not contain the true mode if the true scale is outside that interval.
- Input branch length is much smaller than the true mode (e.g. bad initial guess): `1.5 * bl + one_mutation < true_mode`, and the floor of `0.5` only extends the upper end to `0.5`.
- Input branch length is much larger than the true mode: the grid lower end stays at $0.1 \cdot \text{one\_mutation}$, so the 100 points spread over more decades and the resolution per decade drops; a narrow peak can fall between samples even inside the interval.

## Evidence

Throwaway instrumentation of the per-edge optimizer on `rust` at `77dd3a84`, described in [M-optimize-brent-setup-differs-from-v0.md](M-optimize-brent-setup-differs-from-v0.md#evidence):

- The K80 fixture in [N-optimize-grid-search-can-miss-distant-modes.md](N-optimize-grid-search-can-miss-distant-modes.md) shows how the start affects coverage. With start $0.2$, the best sampled point is $t \approx 0.1615$ on $[0.001, 0.5]$
- **The grid lower end misses maxima below $0.1 \cdot \text{one\_mutation}$.** On 4 optimizations of `ebola/100` (start $t = 0$), the maximum lies at $t \approx 2.4\cdot10^{-6}$, below the grid lower end $5.3\cdot10^{-6}$, and the same 100-point grid returned zero with a log-likelihood shortfall of $1.5\cdot10^{-3}$. These cases came from a grid fallback inside an earlier Newton method; the current safeguarded Newton method has no grid. The reconcile step is now the only grid search; it uses the same lower end, so a maximum below $0.1 \cdot \text{one\_mutation}$ stays outside its grid
- **On the measured example datasets no edge had more than one local maximum** (`flu/h3n2/{20,200}`, `ebola/{20,100}`, `zika/86`, `rsv/a/100`; dense and sparse; `--model infer|jc69`; both methods). The extent question therefore matters for non-unimodal surfaces and very short branches, not for the common case on these datasets

## Impact

On datasets with uncalibrated input trees or bad initial guesses combined with non-unimodal models that force `reconcile_zero_boundary` to grid-search, the reconciled branch length is the best sampled positive point unless zero is better, and there is no test that proves the true mode is on the grid. The behavior is unverified.

## Proposed action

1. Test with a fixture where the input branch length is $100\times$ away from the true mode in each direction (above and below), check whether the interval contains the true mode.
2. If the test fails, consider passing a more informative extent: e.g. the maximum of the input branch length and the standard deviation of the Hamming distance, $\sqrt{p (1 - p) / L}$ for the observed difference fraction $p$ over $L$ sites (at most $1 / (2 \sqrt{L})$), or an invariant derived from the current contribution coefficients.
3. Document the admissibility contract: "the grid covers $[0.1 \cdot \text{one\_mutation},\ \max(1.5 \cdot \text{extent} + \text{one\_mutation}, 0.5)]$; this does not guarantee that the interval contains the optimum".

## Cross-references

- [packages/treetime/src/optimize/zero_boundary.rs](../../packages/treetime/src/optimize/zero_boundary.rs) (`reconcile_zero_boundary`, `grid_search_branch_lengths`)
- [N-optimize-zero-boundary-handled-in-several-places.md](N-optimize-zero-boundary-handled-in-several-places.md): option 2 there needs the extent decided here
- [N-optimize-grid-search-can-miss-distant-modes.md](N-optimize-grid-search-can-miss-distant-modes.md)

## Readiness

The proposed test is evidence gathering, and the alternative extent formulas are speculative. Start implementation only after a failing fixture identifies the required admissible interval.
