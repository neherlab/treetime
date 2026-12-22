# Probability Distributions

Algorithms and code locations: [kb/algo/distribution.md](../algo/distribution.md).

## Closed Forms (`treetime-analytical`)

The validation suite uses these functions as oracles; no command calls them.

- [x] Analytical Gaussian (PDF, product, convolution)
- [x] Analytical Exponential (PDF, convolution, special case a=b)
- [x] Gaussian-Exponential convolution
- [x] ScaledArray pattern (normalized values + log-scale factor), in `treetime-ops`

## Distributions of the Time Inference

- [x] One distribution type (`enum Distribution`: empty, point, range, function), in place of v0's class around `scipy.interpolate.interp1d`
- [x] Point masses (`Distribution::point()`, v0 `Distribution.delta_function()`)
- [x] Grid distributions (uniform grid, linear interpolation, and explicit boundary behavior; [kb/decisions/distribution-tails-and-arithmetic.md](../decisions/distribution-tails-and-arithmetic.md))
- [x] Distribution multiplication (uniform-grid divergence documented in [kb/decisions/distribution-tails-and-arithmetic.md](../decisions/distribution-tails-and-arithmetic.md))
- [/] Distribution division (implemented; [kb/issues/M-distribution-division-by-zero-density-gives-non-finite-values.md](../issues/M-distribution-division-by-zero-density-gives-non-finite-values.md))
- [x] FFT convolution with the trapezoid rule ([kb/decisions/distribution-convolution-trapezoid-rule.md](../decisions/distribution-convolution-trapezoid-rule.md)); the operand tails stay an open issue ([kb/issues/M-distribution-convolution-drops-operand-tails.md](../issues/M-distribution-convolution-drops-operand-tails.md))
- [x] Numerical integration: closed-form mass of each grid cell and tail (`struct MassProfile`), in place of v0's Simpson and trapezoid rules
- [x] Effective support by mass quantiles (`fn rewindow_to_mass()`), in place of v0's density cutoff
- [ ] FWHM calculation ([kb/algo/unimplemented.md](../algo/unimplemented.md#fwhm-computation)); v1 sizes grids by mass
- [ ] Adaptive non-uniform grids (v0 `_adjust_grid()`); v1 grids are uniform, and the forward pass refines the spacing where the posterior needs it ([kb/decisions/timetree-forward-posterior-trimming.md](../decisions/timetree-forward-posterior-trimming.md))

## Branch-Length Distributions (v0 `BranchLenInterpolator`)

- [x] Input mode (Gaussian/Poisson approximation, `enum InputBranchLikelihood`; [kb/decisions/timetree-input-branch-likelihood-first-cell-and-bounds.md](../decisions/timetree-input-branch-likelihood-first-cell-and-bounds.md))
- [x] Marginal mode (from the marginal profiles of the edge, `fn compute_branch_length_distribution()`)
- [ ] Joint mode: removed in v1 ([kb/decisions/ancestral-joint-reconstruction-removed.md](../decisions/ancestral-joint-reconstruction-removed.md))
- [x] Gamma rescaling for the relaxed clock (clock rate times the rate multiplier of the edge)
- [ ] Non-uniform grid with points near zero and quadratic tails; v1 uses a uniform grid ([kb/issues/M-timetree-branch-grid-uniform-resolution.md](../issues/M-timetree-branch-grid-uniform-resolution.md))
