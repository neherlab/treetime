# Chapter 5: Per-edge branch length optimization

Previous: [Chapter 4: Ancestral reconstruction](4-ancestral-reconstruction.md) | Next: [Chapter 6: Zero-length branches](6-zero-length-branches.md)

## The inner optimization problem

Given a phylogenetic tree with fixed topology and fixed ancestral state distributions at every node (from [Chapter 4](4-ancestral-reconstruction.md)), find the branch length `t` for a single edge that maximizes the likelihood. This is a 1D scalar optimization problem -- the innermost layer of the tree refinement architecture.

The per-site conditional likelihood for one edge, using the eigendecomposition from [Chapter 2](2-substitution-models.md), is:

```
L_i(t) = sum_c k_{ic} * exp(lambda_c * t)
```

where `k_{ic}` are precomputed coefficients (depending on endpoint messages, not on t) and `lambda_c` are the model eigenvalues. The total log-likelihood is:

```
log L(t) = sum_i log L_i(t)
```

The optimizer maximizes this 1D function.

## Newton-Raphson (v1, `--optimizer newton`)

Newton-Raphson uses analytical derivatives from the eigendecomposition:

```
t_new = t - f'(t) / f''(t)
```

The derivatives are:

```
f'(t)  = sum_i [sum_c k_{ic} * lambda_c * exp(lambda_c * t)] / L_i(t)
f''(t) = sum_i {[sum_c k_{ic} * lambda_c^2 * exp(lambda_c * t)] / L_i(t) - [f'_i(t)]^2}
```

No numerical differentiation needed. The coefficients `k_{ic}` are computed once per edge (from `msg_to_parent` and `msg_to_child`) and reused across all iterations.

Newton-Raphson converges quadratically near the optimum (each iteration doubles the number of correct digits). v1 iterates in `s = sqrt(t)` and limits one step to an increase of `t` by 1.

**When Newton fails:** If the second derivative `f''(t) >= 0`, the surface is not concave and Newton would move toward a minimum. v1 then steps uphill by the slope divided by the absolute curvature. It keeps a bracket from the signs of the slope and bisects it when a step leaves the bracket or the curvature is zero. The method returns the best evaluated point after at most 50 iterations.

v1 code: `fn newton_sqrt_maximize()` in [`packages/treetime/src/optimize/method_newton.rs#L45-L62`](../../../packages/treetime/src/optimize/method_newton.rs#L45-L62). The safeguards are described in [kb/decisions/optimize-newton-raphson-per-edge.md](../../decisions/optimize-newton-raphson-per-edge.md).

## Brent's method (v0, and the default of v1)

Brent's method (Brent 1973) is a derivative-free bracket-based optimizer. For minimization it combines golden-section search with parabolic interpolation. It converges within a bracket `[a, b]` without requiring derivatives.

Both versions apply Brent in **sqrt(t) space**: the variable `u = sqrt(t)` spreads out the near-zero region (where the likelihood surface is steep) and compresses the large-t region (where it is flat). This improves numerical stability for short branches.

v0 code: `optimal_marginal_branch_length()` calls `gtr.optimal_t_compressed()` which uses `scipy.optimize.minimize_scalar(method='brent')` at [`packages/legacy/treetime/treetime/gtr.py#L816-L920`](../../../packages/legacy/treetime/treetime/gtr.py#L816-L920). When SciPy reports failure, v0 returns the Hamming distance ([`packages/legacy/treetime/treetime/gtr.py#L916-L918`](../../../packages/legacy/treetime/treetime/gtr.py#L916-L918)).

v1 code: `fn solve_brent()` in [`packages/treetime/src/optimize/method_brent.rs#L17-L28`](../../../packages/treetime/src/optimize/method_brent.rs#L17-L28) through `argmin::BrentOpt`, at most 50 iterations. The search interval, the start, the objective, and the tolerance differ from v0 ([kb/issues/M-optimize-brent-setup-differs-from-v0.md](../../issues/M-optimize-brent-setup-differs-from-v0.md)).

## Dispatch and the zero boundary (v1)

`fn optimize_edge_lengths()` in [`packages/treetime/src/optimize/dispatch.rs#L45-L118`](../../../packages/treetime/src/optimize/dispatch.rs#L45-L118) runs the selected method on all edges in parallel. Edges in series, joined by a node with exactly two edges, are optimized as one sum ([kb/decisions/optimize-series-edges-joint-sum.md](../../decisions/optimize-series-edges-joint-sum.md)). After the solver, `fn reconcile_zero_boundary()` in [`packages/treetime/src/optimize/zero_boundary.rs#L57-L77`](../../../packages/treetime/src/optimize/zero_boundary.rs#L57-L77) compares the result with `t = 0`. When zero is better, or the result is zero and zero is not certified as the maximum, it evaluates the likelihood on 100 logarithmically spaced branch lengths from `0.1 / L` to `max(1.5 * current_bl + 1/L, 0.5)` and picks the best of these points and zero.

## Unimodality and local optima

For JC69 and F81 (all binary symmetric models), the per-edge log-likelihood has at most one stationary point -- it is **unimodal**. Any optimization method (Newton, Brent, grid search) converges to the global optimum (Dinh and Matsen 2017).

For K2P (Kimura 2-parameter) and more complex models (HKY, GTR), the likelihood **can have multiple local maxima**. Dinh and Matsen (2017) constructed explicit counterexamples for K2P and proved that the space of rescaled 1D likelihood functions is dense in all continuous non-negative functions on `[0, infinity)`. Any shape is possible.

Practical implication: for GTR models, Newton-Raphson and Brent's method can both converge to a local optimum. The initial guess ([Chapter 8](8-initial-estimation.md)) provides a starting point near the global optimum in typical data. The grid search of v1 samples the surface broadly, but it runs only when the result has to be reconciled with zero.

## Initial branch length estimation

Before the optimization loop starts, each branch needs an initial length estimate. The quality of this estimate affects convergence speed and correctness under multimodal likelihoods.

### v0: Hamming distance with Brent bracket

v0 uses the Hamming distance (fraction of positions differing between parent and child) as the middle point of the bracket for Brent's method, where the search starts:

```
bracket = [-sqrt(4.0), sqrt(hamming_distance), sqrt(4.0)]
```

Since Brent is bracket-based, it does not need a precise starting point -- it searches within `t` in `[0, 4.0]`.

### v1: substitution count from marginal profiles

By default (`--initial-branch-lengths auto`) v1 keeps valid input lengths and estimates only missing or invalid ones, and zero lengths on edges with indels. `always` estimates every edge. The estimate counts substitutions from the marginal reconstruction and divides by the effective alignment length (positions where both parent and child have a known, non-gap state):

```
initial_bl = #subs / effective_length
```

The substitution count comes from `edge_subs()` -- MAP state comparison for dense partitions, marginal-reconstructed states for sparse partitions. Gap positions are excluded from both numerator and denominator. An edge with indels and no substitutions starts at the indel count divided by the indel rate.

v1 code: `guess_initial_branch_lengths()` in [`packages/treetime/src/optimize/dispatch.rs#L210-L256`](../../../packages/treetime/src/optimize/dispatch.rs#L210-L256). See [Chapter 8](8-initial-estimation.md).

## Tool comparison

| Aspect               | v0                         | v1                                                        | RAxML-NG             | IQ-TREE              | PhyML              |
| -------------------- | -------------------------- | --------------------------------------------------------- | -------------------- | -------------------- | ------------------ |
| Per-edge method      | Brent in sqrt(t)           | Brent (default) or Newton-Raphson, both in sqrt(t)        | Newton-Raphson       | NR + bisection       | Cubic spline on f' |
| Derivatives          | None (function only)       | None (Brent); 1st + 2nd analytical (Newton)               | 1st + 2nd analytical | 1st + 2nd analytical | 1st only           |
| Non-concave fallback | N/A (bracket-based)        | N/A (Brent); step = f/\|df\| uphill or bisection (Newton) | Step = -f/\|df\|     | Bisection step       | Bracket shrinking  |
| Max inner iterations | 500 (scipy default)        | 50                                                        | 30                   | 100                  | 1020               |
| Branch bounds        | [0, 4.0]                   | [0, max(1.5 \* current + 1/L, 0.5)] in one step           | [1e-6, 100]          | [1e-6, 10]           | [1e-8, 100]        |
| Near-zero handling   | sqrt(t) reparameterization | sqrt(t) reparameterization + comparison with zero         | z=exp(-t) reparam    | Clamp to min         | Geometric bracket  |
| Initial guess        | Hamming / L                | Input value, else #subs / effective_L                     | Tree builder value   | Tree builder value   | Tree builder value |

Brent handles non-concavity through its bracket but requires more function evaluations. Newton-Raphson converges faster where the surface is concave and needs a safeguard elsewhere.

RAxML, IQ-TREE, and PhyML do not compute initial guesses from sequence divergence -- they use the tree builder's branch lengths as starting points. Their reliability comes from per-branch safeguards (step clamping, bisection fallback, hard bounds), not from initial guess quality.

## References

- Felsenstein, J. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _J. Mol. Evol._ 17:368-376. https://doi.org/10.1007/BF01734359
- Brent, R. P. 1973. _Algorithms for Minimization without Derivatives._ Prentice-Hall. https://maths-people.anu.edu.au/~brent/pd/rpb011i.pdf
- Dinh, V. C., and F. A. Matsen IV. 2017. "The Shape of the One-Dimensional Phylogenetic Likelihood Function." _Ann. Appl. Prob._ 27(3):1646-1677. https://doi.org/10.1214/16-AAP1240
- Nocedal, J., and S. J. Wright. 2006. _Numerical Optimization._ 2nd ed. Springer. https://doi.org/10.1007/978-0-387-40065-5
- Stamatakis, A. 2014. "RAxML Version 8." _Bioinformatics_ 30(9):1312-1313. https://doi.org/10.1093/bioinformatics/btu033
- Nguyen, L.-T., H. A. Schmidt, A. von Haeseler, and B. Q. Minh. 2015. "IQ-TREE." _Mol. Biol. Evol._ 32(1):268-274. https://doi.org/10.1093/molbev/msu300
- Guindon, S., and O. Gascuel. 2003. "A Simple, Fast, and Accurate Algorithm." _Syst. Biol._ 52(5):696-704. https://doi.org/10.1080/10635150390235520
