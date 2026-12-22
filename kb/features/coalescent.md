# Coalescent

Kingman coalescent prior over node times in `timetree`, in decimal calendar years. The expected lineage counts (`struct LineageExpectation`) supply the prior, the statistics of the $T_c$ fit, the polytomy merger rates, the reported likelihood and the convergence trace. Model and formulas: [kb/algo/coalescent.md](../algo/coalescent.md).

## Coalescent Model

- [x] Expected lineage count $\bar k(t)$ from the node posteriors, or from Gaussian node marginals in the init phase ([kb/decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md](../decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md))
- [x] Mean-field prior per node, local in its own time
- [x] Per-lineage merger rate $\kappa(t)=\max(1/2,\bar k-1)/(2T_c)$ for polytomy resolution
- [x] Each node counts with its actual number of mergers; v0 uses a fixed multiplicity of 2 ([kb/v0-errata/coalescent-total-lh-fixed-multiplicity.md](../v0-errata/coalescent-total-lh-fixed-multiplicity.md))
- [x] Bad branches count in the lineage counts by the survival of their posterior, and an undated leaf's posterior carries its leaf factor; only a node without a posterior or a time counts as surviving at all times ([kb/decisions/timetree-undated-leaves-enter-lineage-counts-by-posterior.md](../decisions/timetree-undated-leaves-enter-lineage-counts-by-posterior.md))
- [ ] v0 parity of the reported likelihood: v1 reports the expected complete-data log-likelihood, v0 the edge-based total likelihood. See [kb/decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md](../decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md#the-reported-coalescent-likelihood-is-a-diagnostic)
- [ ] Point-time lineage counts, the v0 default ([kb/issues/M-timetree-n-branches-posterior-unimplemented.md](../issues/M-timetree-n-branches-posterior-unimplemented.md))

## Time Scale $T_c$

- [x] Constant $T_c$ (`--coalescent <TC>`): a bare number is in substitutions per site, the unit of v0 and augur, and is converted to years with the clock rate at the start of every refinement round and after the final clock estimate, as v0 divides by the clock rate ([packages/legacy/treetime/treetime/wrappers.py#L536-L538](../../packages/legacy/treetime/treetime/wrappers.py#L536-L538)); a number with the unit `y`, `w` or `d` is a time in years, weeks or days and stays fixed
- [x] Optimal constant $T_c$ (`--coalescent opt`): the closed form $T_c^{*}=I/M$ of the pair-rate integral $I$ and the merger count $M$, solved as a skyline with one segment; v0 uses Brent's method ([kb/decisions/coalescent-analytic-tc-optimization.md](../decisions/coalescent-analytic-tc-optimization.md))
- [x] Skyline (`--coalescent skyline`): piecewise-constant $T_c$ on equal-width segments (`--n-skyline`, default 20), a convex Newton solve in $\ln T_c$ with a smoothness penalty (`--skyline-stiffness`, default 2, above 0 for more than one segment); v0 fits a piecewise-linear $\ln T_c$ with SLSQP ([kb/decisions/coalescent-skyline-convex-log-tc.md](../decisions/coalescent-skyline-convex-log-tc.md))
- [x] Confidence bands from the full inverse Hessian in $\ln T_c$, for the skyline and the optimal constant (`--coalescent-confidence`; [kb/decisions/coalescent-skyline-hessian-confidence-bands.md](../decisions/coalescent-skyline-hessian-confidence-bands.md)); on simulated data the bands cover less than stated ([kb/issues/M-coalescent-tc-band-undercovers-on-simulated-data.md](../issues/M-coalescent-tc-band-undercovers-on-simulated-data.md))
- [x] The solve needs no start value. A tree without a time span or without mergers stops the run with an error, without a fallback time scale
- [/] $T_c(t)$ outside the segments takes the value of the first or last segment; the policy is open ([kb/issues/N-coalescent-skyline-extrapolation-policy-undecided.md](../issues/N-coalescent-skyline-extrapolation-policy-undecided.md))
- [ ] Empirical skyline (v0 `skyline_empirical()`, called by no v0 command)

Timing of the fits in the refinement loop and the output files: [timetree.md](timetree.md).
