# Direct weighting of a Range evaluates the weight only at endpoints

`distribution_multiply_by_fn` handles `Distribution::Range` by calling `distribution.t()` and `distribution.y()`, which for a Range return exactly 2 elements (the boundary coordinates and their uniform amplitude). A nonlinear weight is then evaluated at only those two grid points, and the result is reconstructed as a `Distribution::Function` via linear interpolation.

The grid interpolates negative log density [packages/treetime-grid/src/grid_fn.rs#L311-L315](../../packages/treetime-grid/src/grid_fn.rs#L311-L315). It represents a linear cost exactly, even when the density is nonlinear. For a curved test cost $H(t)=(t/10)^2$ on a uniform range $[0,10]$, the endpoint costs are 0 and 1. At $t=5$ the interpolated cost is $1/2$, but direct evaluation gives $1/4$. Relative to the peak, the densities are $e^{-1/2}$ and $e^{-1/4}$ respectively.

## Affected code

- [`packages/treetime-distribution/src/distribution_ops/multiply_by_fn.rs#L21-L27`](../../packages/treetime-distribution/src/distribution_ops/multiply_by_fn.rs#L21-L27): the Range branch extracts the two endpoints via `distribution.t()` and `distribution.y()` and evaluates the weight on it
- [`packages/treetime/src/coalescent/mean_field.rs`](../../packages/treetime/src/coalescent/mean_field.rs): `CoalescentPrior::node_contribution` is nonlinear in the time through the lineage integrals and the merger term in $\ln T_c$

## Impact

No production path reaches the endpoint-only evaluation. The only callers that can pass a Range are the coalescent factors of tips and of dated internal nodes whose children send no message, and `fn apply_node_coalescent_factor()` [packages/treetime/src/timetree/inference/coalescent_factor.rs#L29-L55](../../packages/treetime/src/timetree/inference/coalescent_factor.rs#L29-L55) first converts a Range date into a `Distribution::Function` with hard edges on a grid at the time resolution of the coalescent prior (`time_resolution()`, at least 2 and at most `GRID_POINTS` points). The coalescent factor of internal nodes, `fn apply_coalescent_prior()` [packages/treetime/src/timetree/inference/coalescent_factor.rs#L10-L27](../../packages/treetime/src/timetree/inference/coalescent_factor.rs#L10-L27), receives the product of the child messages.

The defect remains in the API of `distribution_multiply_by_fn()`: a direct call with a Range gives a result whose interior values are wrong by more than the project numerical contract ($> 1\mathrm{e}{-6}$) for a curved cost such as the example above.

> [!IMPORTANT]
> **Decision required.** Choose whether to reject Range input in `distribution_multiply_by_fn()` with an error, or to grid it there as `apply_node_coalescent_factor()` does, so the gridding has one owner.

## Constraint

If the function accepts ranges, it needs a concrete interior grid for nonlinear weights that bounds the number of grid points. The grid choice is an implementation detail only if it reproduces the v0 oracle within the numerical contract.

## Related issues

- [kb/decisions/distribution-tails-and-arithmetic.md](../decisions/distribution-tails-and-arithmetic.md): approved uniform-grid resolution contract for distribution arithmetic

## Proposed implementation plan

For the rejection option, the Range branch of `fn distribution_multiply_by_fn()` is at `multiply_by_fn.rs` L22-L25, and `fn apply_node_coalescent_factor()` grids a Range at `coalescent_factor.rs` L38-L50 before the call.

1. Make `fn distribution_multiply_by_fn()` reject `Distribution::Range` with `make_error!`, because only the caller knows the grid resolution (`time_resolution()` of the coalescent prior). `Distribution::Point` stays accepted: a point has one abscissa, so the evaluation there is exact
2. Keep the gridding in `fn apply_node_coalescent_factor()` as the one owner; no other caller passes a Range (`fn apply_coalescent_prior()` receives the product of child messages)
3. In `packages/treetime-distribution/src/distribution_ops/__tests__/test_multiply_by_fn.rs`, use the quadratic cost above. Check the error for a range, the exact cost for a point at 5 and the midpoint cost of a function sampled at 0, 5 and 10. Check that a leaf range still reaches the function path in `fn apply_node_coalescent_factor()`
4. Validation: `just check`, `just test-rs`
