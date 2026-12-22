# Branch-length optimization: convergence and robustness

## Sparse convergence

**P1. Monotonic variable position set.** Once a position enters the variable set on any edge, it remains variable in subsequent iterations. The distributions at those positions continue updating; only set membership is frozen.

> [!IMPORTANT]
> **Investigation required.** The reported two-cycle used an older `sc2/2844` tree with lengths in years and 340 unmatched sequences. Check whether classification still oscillates and whether it changes the objective. Freezing membership makes the result depend on earlier iterations.

**P2. Transparent variable/fixed boundary.** Ensure that a position's eigendecomposition coefficient is numerically identical regardless of whether it is evaluated via the variable path (individual posterior) or the fixed path (bucketed canonical profile).

- Addresses: the fundamental source of the discontinuity. If both paths produce the same coefficient, reclassification is harmless.
- Approach: for fixed positions, verify that the bucketed canonical profile matches what the individual posterior would produce. Positions where they diverge are promoted to variable.
- Pros: the variable/fixed boundary becomes a pure performance optimization with no numerical effect. No history-dependence concern.

**P3. Per-position sparse evaluator.** Compare individual evaluation with grouped evaluation. Expanding a shared profile into identical copies cannot recover information lost during propagation. Compare the profiles themselves with dense inference.

## Outer loop

<a id="indel-rate-caching"></a>**P4. Indel rates.** Recounting keeps the estimated rates (`packages/treetime/src/optimize/indel.rs`). The alternative is [optimize-indel-rate-per-iteration-reestimation.md](optimize-indel-rate-per-iteration-reestimation.md).

**P5. SQUAREM acceleration.** Try accelerating the branch-length updates with squared polynomial extrapolation (Varadhan and Roland 2008).

Each SQUAREM step takes two plain EM steps $\theta_1 = F(\theta_0)$, $\theta_2 = F(\theta_1)$, computes $r = \theta_1 - \theta_0$ and $v = (\theta_2 - \theta_1) - r$, then extrapolates:

$$\theta_{\text{sq}} = \theta_0 - 2\alpha\, r + \alpha^2 v$$

where $\theta_i$ are parameter vectors at successive EM iterations, $F$ is the EM fixed-point map, $r$ and $v$ are first- and second-order displacement vectors, and $\alpha = -\sqrt{\|r\|^2 / \|v\|^2}$ is the step-length ratio. Falls back to $\theta_2$ if the extrapolated point worsens the objective.

**P6. DAAREM acceleration.** Anderson acceleration with restarts and monotonicity enforcement (Henderson and Varadhan 2019).

Uses a window of $m$ previous iterates ($m = 5\text{--}10$) and residuals to solve a constrained least-squares problem, where $m$ is the window size. Combines periodic restarts, damping, and monotonicity enforcement.

The window needs storage proportional to the parameter count times the window size. Compare both methods at the same objective and count all evaluations, including rejected steps.

## Per-edge optimization

**P7. Progressive tolerance tightening.** The v0 schedule and the open comparison with the v1 Brent settings are in [kb/issues/M-optimize-brent-setup-differs-from-v0.md](../issues/M-optimize-brent-setup-differs-from-v0.md).

## Model integration

**P9. GTR inference in the optimization loop.** See [kb/issues/M-optimize-marginal-loop-lacks-optional-gtr-refit.md](../issues/M-optimize-marginal-loop-lacks-optional-gtr-refit.md).

## Rejected approaches

| Approach                            | Reason                                                                                                                                                                                                                                                                                                                                                                                                       |
| ----------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Nesterov/momentum acceleration      | Aujol, Dossal, and Rondepierre (2019): can be worse than plain iteration on sharp functions. Phylogenetic BL surfaces have sharp ridges near $t = 0$. Peng and Yin (2024): optimal stepsizes outperform momentum for two-block coordinate descent.                                                                                                                                                           |
| Golden Section as standalone method | Brent subsumes it. No scenario where Golden Section alone is preferable on the smooth phylogenetic likelihood.                                                                                                                                                                                                                                                                                               |

## References

- Aujol, J.-F., C. Dossal, and A. Rondepierre. 2019. "Optimal Convergence Rates for Nesterov Acceleration." SIAM Journal on Optimization 29(4):3131-3153. https://doi.org/10.1137/18m1186757
- Henderson, N. C., and R. Varadhan. 2019. "Damped Anderson Acceleration With Restarts and Monotonicity Control for Accelerating EM and EM-like Algorithms." Journal of Computational and Graphical Statistics 28(4):834-846. https://doi.org/10.1080/10618600.2019.1594835
- Peng, W., and W. Yin. 2024. "Optimal Stepsizes for Two-Block Alternating Gradient Descent." arXiv 2405.16020. https://arxiv.org/abs/2405.16020
- Varadhan, R., and C. Roland. 2008. "Simple and Globally Convergent Methods for Accelerating the Convergence of Any EM Algorithm." Scandinavian Journal of Statistics 35(2):335-353. https://doi.org/10.1111/j.1467-9469.2007.00585.x
