# Unimplemented Algorithms

Algorithms present in v0 Python that v1 Rust does not implement, because they are not ported or were removed on purpose.

---

## Joint ML

<a id="gloss-use-1"></a>Joint maximum likelihood <sup>[1](#gloss-1)</sup> reconstruction finds the single most likely assignment of ancestral states across all nodes simultaneously, rather than marginalizing over alternatives at each node independently (<a id="cite-1"></a>[Pupko et al. 2000](https://doi.org/10.1093/oxfordjournals.molbev.a026369) [[1](#ref-1)]). It uses <a id="gloss-use-2"></a>traceback pointers <sup>[2](#gloss-2)</sup> (argmax) instead of marginalization (sum), analogous to the Viterbi algorithm for <a id="gloss-use-3"></a>HMMs <sup>[3](#gloss-3)</sup> compared with the forward-backward algorithm.

v0: `_ml_anc_joint()` (`#_ml_anc_joint`) in [`packages/legacy/treetime/treetime/treeanc.py#L934-L1084`](../../packages/legacy/treetime/treetime/treeanc.py#L934-L1084).
v1: not implemented. `--method-anc` accepts `marginal` and `parsimony` only, so the parser rejects `joint` like any unknown value. See [kb/decisions/ancestral-joint-reconstruction-removed.md](../decisions/ancestral-joint-reconstruction-removed.md).

### Algorithm

Backward pass (lines 960-1014):

- `joint_Lx[L, n_states]`: likelihood array
- `joint_Cx[L, n_states]`: argmax traceback indices (uint16)
- For each parent state j: `msg_to_parent = log(P(t))[:,j] + msg_from_children`
- `joint_Cx[:,j] = argmax(msg_to_parent)`, `joint_Lx[:,j] = max(msg_to_parent)`

Root (lines 1016-1039):

- `root.joint_Lx = msg_from_children + log(Pi)`
- Sequence chosen from normalized profile

Forward pass (lines 1043-1063):

- `node.seq_idx = choose(parent.seq_idx, node.joint_Cx.T)` - traceback via argmax pointers

---

## Local Outlier Filter

An outlier filter that compares the sampling date of each tip with the time that its neighborhood in the tree implies, instead of with the global root-to-tip regression line. v0 selects it with `--clock-filter-method=local`.

v0: `local_filter()` (`#local_filter`), `calculate_node_timings()` (`#calculate_node_timings`), `collect_node_info()` (`#collect_node_info`), `flag_outliers()` (`#flag_outliers`) in [`packages/legacy/treetime/treetime/clock_filter_methods.py#L43-L219`](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L43-L219).
v1: not ported. v1 has only the filter on the interquartile distance of the regression residuals, and the CLI rejects `--clock-filter-method` as not available.

### Algorithm

1. `collect_node_info()` (lines 159-219): Counts the mutations of each branch (from the reconstructed sequences, or branch length times sequence length without an alignment). A tip date counts as exact when its uncertainty is at most 1.01 times the 90th percentile of all date uncertainties. Exact tips without mutations count as date observations of their parent, whose `avg_date` is the mean of these dates.

2. `calculate_node_timings()` (lines 108-156): Estimates the time `tau` of each node in one postorder and one preorder pass with Gaussian weights. With `mu` the clock rate times the sequence length, a date observation has the standard deviation `3 / mu`, and a branch with `n` mutations has the variance `(n + 0.2) / mu^2`. Returns the standard deviation of `avg_date - tau` over the exact tips as the z-score scale.

3. `flag_outliers()` (lines 71-105): Flags each tip whose z-score, `(avg_date - tau) / scale`, exceeds the threshold in magnitude. A tip with a date range must have both range ends on the same side. Children of the root are never flagged. The diagnosis is `date_too_late`, `date_too_early`, or `excess_mutations`; the last two share a z-score sign, and `date_too_early` applies when the tip lies further from its parent in time than its mutations explain.

---

## Full Covariance Matrix

For $N$ tips, the $N\times N$ covariance matrix $M$ enters phylogenetic <a id="gloss-use-4"></a>GLS <sup>[4](#gloss-4)</sup> regression. For tips $i$ and $j$, $M_{ij}$ is the sum of the branch variances on their shared path from the root. No v0 command builds this matrix: the `--covariation` regression reaches the same sums by the message passing of `propagate_averages()`, and nothing in v0 calls `Cov()` or `CovInv()`.

v0: `Cov()` (`#Cov`), `CovInv()` (`#CovInv`), `recurse()` (`#recurse`) in [`packages/legacy/treetime/treetime/treeregression.py#L125-L155`](../../packages/legacy/treetime/treetime/treeregression.py#L125-L155).
v1: intentionally removed. The regression is ordinary least squares and `--covariation` is retired; the rate uncertainty for rate susceptibility comes from the Gaussian timetree ([kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md)).

### Algorithm

`Cov()`: Adds the variance of each branch to the entries of all pairs of tips below the branch.

`CovInv()`: Computes the inverse recursively from child inverse blocks and rank-one corrections. This avoids calling a generic dense matrix inversion, but `full_matrix=True` still materializes an $N\times N$ result and allocates a dense matrix for every internal clade. Its cost is therefore at least $\Omega(N^2)$ and depends on topology; the repeated allocations can sum to $O(N^3)$ on a caterpillar tree. The separate sufficient-statistics regression path is the $O(N)$ algorithm.

---

## Numerical Hessian for Root Position

Extends the two-parameter <a id="gloss-use-5"></a>Hessian <sup>[5](#gloss-5)</sup> of the regression (rate, intercept) with a third parameter, the split position `x` on the branch of the best root, whose curvature comes from finite differences.

v0: within `find_best_root()` (`#find_best_root`) in [`packages/legacy/treetime/treetime/treeregression.py#L355-L382`](../../packages/legacy/treetime/treetime/treeregression.py#L355-L382).
v1: not ported. The regression reports no Hessian; the Gaussian timetree gives a root-time standard deviation ([`packages/treetime/src/clock/gaussian.rs`](../../packages/treetime/src/clock/gaussian.rs)), not the uncertainty of the root position on the tree.

### Algorithm

After finding the best root position `x*`:

1. Start with the 2x2 Hessian of the rate and intercept.
2. Evaluate the regression at `y- = x* - 0.001` and `y+ = x* + 0.001`, clamped to 0.0001 to 0.9999.
3. Set `H[2,2] = (Cost(y-) + Cost(y+) - 2*Cost(x*)) / (y+ - y-)^2`. With symmetric steps, v0 gets one quarter of the central second difference. At a clamped endpoint the steps can be unequal. See [kb/v0-errata/clock-root-position-curvature-uses-full-span.md](../v0-errata/clock-root-position-curvature-uses-full-span.md).
4. Leave the cross terms `H[2,0]` and `H[2,1]` at zero: their finite differences are commented out in v0.
5. Invert the 3x3 Hessian to get the covariance matrix.

---

## Site-Specific GTR (Full)

Extension of <a id="gloss-use-6"></a>GTR <sup>[6](#gloss-6)</sup> where equilibrium frequencies vary per alignment site, requiring per-site eigendecomposition. Standard GTR uses `Pi[n_states]`; full site-specific GTR extends to `Pi[n_states, seq_len]`. More expensive than a partition with one rate matrix for all its sites, because the eigenvectors change per site.

Known issue: [kb/issues/M-gtr-site-specific-model-not-implemented.md](../issues/M-gtr-site-specific-model-not-implemented.md).

v0: `GTR_site_specific(GTR)` (`#GTR_site_specific`) in [`packages/legacy/treetime/treetime/gtr_site_specific.py#L1-L495`](../../packages/legacy/treetime/treetime/gtr_site_specific.py#L1-L495).
v1: not implemented.

In v0 the model is reachable only from Python (`TreeAnc.infer_gtr(site_specific=True)`, and `optimize_tree_marginal(site_specific_gtr=True)`): no v0 command has a flag for it.

### Key methods

`_make_expQt_interpolator()` (`#_make_expQt_interpolator`) (lines 331-348): Pre-computes exp(Qt) of every site on a grid of 61 values of t, then interpolates linearly, so the tree traversal computes no matrix exponential per branch.

`infer()` (`#infer`) (lines 208-311): Site-specific inference accumulates per-site statistics:

- `n_ija[state_i, state_j, site]`: transition counts per site
- `T_ia[state_i, site]`: total time in state i per site

---

## FFT Convolution with Delta Approximation

The <a id="gloss-use-7"></a>FFT <sup>[7](#gloss-7)</sup> convolution in v0 replaces a node distribution that is much narrower than the branch distribution by a delta function at its peak, and shifts the branch distribution instead of running the FFT.

v0: `NodeInterpolator.convolve_fft()` (`#NodeInterpolator`, `#convolve_fft`) in [`packages/legacy/treetime/treetime/node_interpolator.py#L161-L267`](../../packages/legacy/treetime/treetime/node_interpolator.py#L161-L267).
v1: not ported for sampled functions. A `Point` distribution shifts the other operand, but a narrow function is resampled with the wide one to the finer spacing, up to the grid point limit ([kb/issues/M-timetree-narrow-branch-distribution-forces-millions-of-grid-points.md](../issues/M-timetree-narrow-branch-distribution-forces-millions-of-grid-points.md)). The other steps have v1 counterparts: the FFT with the trapezoid rule ([kb/decisions/distribution-convolution-trapezoid-rule.md](../decisions/distribution-convolution-trapezoid-rule.md)), and exponential tilting in place of v0's linear tail extrapolation ([kb/decisions/distribution-convolution-tails-by-exponential-tilting.md](../decisions/distribution-convolution-tails-by-exponential-tilting.md)).

### Algorithm

1. Use the <a id="gloss-use-8"></a>FWHM <sup>[8](#gloss-8)</sup> of each distribution to set the grid spacing `dt = max(0.005 * one_mutation, min(FWHM_node, FWHM_branch) / fft_grid_size)`, with `fft_grid_size` 150 by default.
2. Take the delta path when the effective support of the node distribution is less than `FWHM_branch / fft_grid_size` and its FWHM is below `4 * dt`. The result is the branch distribution shifted by the peak position of the node distribution, scaled by the integral of the node distribution.
3. Stop with an error in the reverse case, a branch distribution much narrower than the node distribution.
4. Otherwise run the FFT.

---

## Composite Simpson Convolution on an Adaptive Output Grid

Non-uniform-grid convolution that evaluates each output point by <a id="gloss-use-9"></a>composite Simpson quadrature <sup>[9](#gloss-9)</sup>, then adds output points where the interpolation error is large. v0 uses it for joint time inference, and for marginal time inference without the FFT.

v0: `NodeInterpolator.convolve()` (`#NodeInterpolator`, `#convolve`), `_evaluate_convolution()` (`#_evaluate_convolution`) in [`packages/legacy/treetime/treetime/node_interpolator.py#L268-L409`](../../packages/legacy/treetime/treetime/node_interpolator.py#L268-L409).
v1: not ported. v1 convolves two functions on a uniform grid by the trapezoid rule over each overlap ([kb/decisions/distribution-convolution-trapezoid-rule.md](../decisions/distribution-convolution-trapezoid-rule.md)).

### Algorithm

1. Construct an initial non-uniform output grid: linear spacing near the predicted convolution peak and quadratic spacing in long tails.
2. Let $f$ and $g$ be the two operands and $\tau$ the integration variable. At each output time $t$, use `Distribution.integrate_simpson()` to evaluate $\int f(\tau)g(t-\tau)\,d\tau$. That helper uses a fixed odd number of points on intervals split around the integrand peak, without recursive subdivision.
3. Estimate the interpolation error at each inner grid point from the second difference of the neg-log values, and insert up to 10 points per grid interval where it exceeds the tolerance, which loosens away from the peak. This refinement runs once.

---

## FWHM Computation

Full width at half maximum of a discretized probability distribution: the region where `-log(P) < -log(P_max) + ln(2)`. v0 derives the grid spacing of the FFT convolution and the output grid of the Simpson convolution from it.

v0: `Distribution.calc_fwhm()` (`#Distribution`, `#calc_fwhm`) in [`packages/legacy/treetime/treetime/distribution.py#L24-L66`](../../packages/legacy/treetime/treetime/distribution.py#L24-L66).
v1: not implemented. v1 sizes grids by probability mass (`fn rewindow_to_mass()` in [`packages/treetime-distribution/src/distribution_ops/mass_domain.rs`](../../packages/treetime-distribution/src/distribution_ops/mass_domain.rs)).

### Algorithm

1. Subtract the smallest neg-log value.
2. Find the first and the last grid point with a value below `ln(2)`.
3. Return the distance between the grid point before the first and the grid point after the last, without interpolation between grid points.

---

## Random GTR Generation

Testing utility that generates random GTR models from prior distributions. Useful for verifying GTR algorithms work for arbitrary (not just named) models.

v0: `GTR.random()` (`#GTR`, `#random`) in [`packages/legacy/treetime/treetime/gtr.py#L464-L489`](../../packages/legacy/treetime/treetime/gtr.py#L464-L489).
v1: the library has no counterpart. The tests draw random models with `SubstitutionModel::random()` in [`packages/treetime-simulation/src/substitution_model.rs`](../../packages/treetime-simulation/src/substitution_model.rs) and with the `proptest` generators of [`packages/treetime/src/test_utils/gtr_generators.rs`](../../packages/treetime/src/test_utils/gtr_generators.rs).

### Algorithm

1. Draw one independent `Uniform(0, 1)` value for each equilibrium-frequency entry.
2. Draw one independent `Uniform(0, 1)` value for every exchangeability-matrix entry.
3. Pass the equilibrium frequencies $\pi$, the exchangeability matrix $W$ and the caller-provided rate $\mu$ to `assign_rates()`, which normalizes $\pi$, clears the diagonal of $W$, rescales $W$ to TreeTime's average-rate convention, adjusts $\mu$ by the same scale, and computes the eigendecomposition. Although `assign_rates()` briefly assigns $(W+W^\top)/2$, the next assignment overwrites that value with the scaled original matrix; random output is therefore not guaranteed to be reversible.

---

## File-Based GTR Loading

Reads the text that `str(gtr)` writes, the content of v0's `sequence_evolution_model.txt`, back into a custom GTR model for `--custom-gtr`. The parser looks for three labeled sections: the rate line `Substitution rate (mu):`, the frequency lines after `Equilibrium frequencies (pi_i):` (one `<state>: <value>` line per state, ending at a blank line; the states must form a known alphabet), and the matrix after `Symmetrized rates from j->i (W_ij):` (a header row of states, then one row per state). `GTR.custom()` then normalizes π and W again and scales μ by the mean rate of W. The written text rounds μ to 6 decimals and π and W to 4 decimals, so a model read back differs from the model that was written.

v0: `GTR.from_file()` (`#GTR`, `#from_file`) in [`packages/legacy/treetime/treetime/gtr.py#L175-L233`](../../packages/legacy/treetime/treetime/gtr.py#L175-L233), called for `--custom-gtr` in [`packages/legacy/treetime/treetime/wrappers.py#L42-L53`](../../packages/legacy/treetime/treetime/wrappers.py#L42-L53).
v1: the v0 text format is not read. `ancestral --model-file` reads the JSON model document of v1 with its units and site ranges ([kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md)).

### File format

```
Substitution rate (mu): 0.003421

Equilibrium frequencies (pi_i):
  A: 0.2983
  C: 0.1836
  G: 0.1963
  T: 0.3218

Symmetrized rates from j->i (W_ij):
	A	C	G	T
  A	0.0	1.2	2.5	0.8
  C	1.2	0.0	0.9	3.1
  G	2.5	0.9	0.0	0.7
  T	0.8	3.1	0.7	0.0
```

---

## Tracked Elsewhere

- **Point-time lineage counts of the coalescent prior** (v0 default; `--n-branches-posterior` selects the posterior counts, the only choice in v1): [kb/issues/M-timetree-n-branches-posterior-unimplemented.md](../issues/M-timetree-n-branches-posterior-unimplemented.md)
- **Plots of `timetree`** (`--plot-rtt`, `--plot-tree`, skyline): [kb/issues/M-timetree-plot-unimplemented.md](../issues/M-timetree-plot-unimplemented.md)
- **Greedy polytomy resolution** (`--greedy-resolve`): [kb/decisions/timetree-stochastic-polytomy-resolution.md](../decisions/timetree-stochastic-polytomy-resolution.md)

---

## Glossary

1. <a id="gloss-1"></a> **Joint maximum likelihood (ML).** Choose the most likely combination of states across nodes at a site. [↩](#gloss-use-1)
2. <a id="gloss-2"></a> **Traceback pointer.** Stored choice of the best child state for a given parent state. [↩](#gloss-use-2)
3. <a id="gloss-3"></a> **Hidden Markov model (HMM).** A sequence model in which hidden states form a Markov chain and generate observations. [↩](#gloss-use-3)
4. <a id="gloss-4"></a> **Generalized least squares (GLS).** Regression that weights residuals using the inverse of their covariance matrix. [↩](#gloss-use-4)
5. <a id="gloss-5"></a> **Hessian.** Matrix of second partial derivatives of the objective with respect to the fitted parameters. [↩](#gloss-use-5)
6. <a id="gloss-6"></a> **General time reversible (GTR).** Substitution model specified by exchangeabilities, equilibrium frequencies and a rate scale. [↩](#gloss-use-6)
7. <a id="gloss-7"></a> **Fast Fourier transform (FFT).** Algorithm for computing a discrete Fourier transform. A convolution can use two forward transforms and an inverse transform. [↩](#gloss-use-7)
8. <a id="gloss-8"></a> **Full width at half maximum (FWHM).** Distance between the outer crossings of half the peak height. [↩](#gloss-use-8)
9. <a id="gloss-9"></a> **Composite Simpson quadrature.** Numerical integration by fitting a quadratic over each pair of adjacent subintervals. [↩](#gloss-use-9)

## References

1. <a id="ref-1"></a>Pupko, Tal, Itsik Pe'er, Ron Shamir, and Dan Graur. 2000. "A fast algorithm for joint reconstruction of ancestral amino acid sequences." _Molecular Biology and Evolution_ 17(6):890-896. https://doi.org/10.1093/oxfordjournals.molbev.a026369 [↩](#cite-1)
