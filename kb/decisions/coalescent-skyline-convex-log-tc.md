# Skyline Tc solved by exact convex Newton in log Tc

v1 estimates the piecewise-constant skyline $T_c(t)$ by an exact convex
optimization in the log time scale $z_i = \ln T_{c,i}$.

**Type**: Implementation change (parametrization and solver; also diverges from
v0's optimizer, extending the constant-$T_c$ decision to the skyline).

**v0**: `Coalescent.optimize_skyline()` at
[`packages/legacy/treetime/treetime/merger_models.py#L281-L318`](../../packages/legacy/treetime/treetime/merger_models.py#L281-L318) defaults to
`scipy.optimize.minimize(method='SLSQP')`.

**v1**: `optimize_skyline()` at
[`packages/treetime/src/coalescent/skyline.rs`](../../packages/treetime/src/coalescent/skyline.rs).

## Background

Splitting the tree into segments with constant $T_c$, the constant-$T_c$ likelihood
(see [coalescent-analytic-tc-optimization.md](coalescent-analytic-tc-optimization.md))
applies per segment. Writing $z_i = \ln T_{c,i}$ (so the coalescent rate is
$1/T_{c,i} = e^{-z_i}$) and penalizing squared log-fold-changes of $T_c$, the cost
to minimize is

$$
C(z) = \sum_i \big(I_i\,e^{-z_i} + M_i z_i\big) + \frac{\gamma}{2}\sum_i (z_{i+1}-z_i)^2,
$$

with $I_i$ the integral of the expected pair count over segment $i$ and $M_i$ its expected merger count. Each data term
is convex ($e^{-z_i}$ convex, $M_i z_i$ linear) and the penalty is a PSD quadratic,
so $C$ has a unique minimizer, found by Newton's method on the symmetric tridiagonal
Hessian (`solve_tridiagonal`, $O(n)$ per step), warm-started from the decoupled optimum
$z_i = \ln(I_i/M_i)$ (the pooled log ratio when this is not finite) and globalized with an Armijo line search. This is a
Poisson-likelihood / Gaussian-smoothing MAP estimate — the frequentist analog of the
Bayesian GMRF skygrid, which is likewise formulated on $\log$ effective population
size.

## Rationale

- **Convex with a unique optimum.** In $z = \ln T_c$ the data term is convex and the
  penalty is a PSD quadratic, so there are no local optima and no simplex or bracket
  to tune. Optimizing $T_c$ directly is not convex.
- **Scale-independent smoothing.** The penalty charges $(z_{i+1}-z_i)^2 = [\ln(T_{c,i+1}/T_{c,i})]^2$, i.e. squared log-fold-changes, so the stiffness is
  dimensionless and its effect does not depend on the absolute scale of $T_c$ (or the
  time unit). In the earlier $x = 1/T_c$ parametrization the penalty
  $(x_{i+1}-x_i)^2$ carried units of time$^{-2}$, so the same stiffness meant
  different smoothing at different scales.
- **Positivity for free.** $T_c = e^z > 0$ for any real $z$, so the Newton step needs
  no positivity cap — only an Armijo line search for global convergence (the data
  term is no longer quadratic in the optimization variable, so Newton is iterative).
- **Exact and cheap.** A few $O(n)$ Newton steps versus many derivative-free
  objective evaluations, each rebuilding the merger-rate integral.
- **Reported likelihood.** [packages/treetime/src/coalescent/mean_field.rs#L484-L518](../../packages/treetime/src/coalescent/mean_field.rs#L484-L518) integrates the expected pair count on the lineage grid and attributes mergers by node survival probability. The solve uses these same statistics as `expected_log_likelihood()`, which reports $-\sum_i (I_i/T_{c,i} + M_i \ln T_{c,i})$ without the smoothing penalty.

## Equal-width segment boundaries

Segments are equally spaced over the tree's time span (`equal_width_boundaries`, a
`linspace`). An earlier design placed boundaries at merger-time quantiles so every
segment would own mergers ($M_i>0$), keeping the linear $M_i z_i$ term active and
each per-segment optimum finite even without smoothing. That guarantee turned out to
be illusory and costly:

- **It is conditional and unenforced.** By pigeonhole, quantile bins can give every
  segment a merger only when `n_points` does not exceed the number of merger times —
  which depends on topology (polytomies) and bad-branch exclusion, is unknown when
  the user picks `n_points`, and is already violated in the test suite (5 segments on
  a tree with 2 mergers). Outside that regime quantile bins also leave empty
  segments, so well-posedness rests on `stiffness > 0` regardless.
- **Ties produce zero-width segments.** Coincident merger times (polytomies) collapse
  adjacent quantile boundaries into degenerate zero-width segments.
- **Variable widths make the stiffness scale-ambiguous.** On a non-uniform grid
  $\sum (z_{i+1}-z_i)^2$ penalizes fold-change per segment *index*, ignoring the time
  gap. On a uniform grid the gaps are equal. The penalty approximates the grid spacing times $\int (d\ln T_c/dt)^2\,dt$, so changing the segment count changes the smoothing.

Equal width wins on tie-robustness, on a well-defined stiffness, and on simplicity
(the sort/quantile/clamp/tie logic is gone), and it matches the skygrid we emulate,
which uses a regular grid and lets the smoothing carry low-data cells. The cost is
that merger-sparse regions (typically near the root and the tips) can yield empty
segments ($M_i=0$); their $z_i$ is then pinned by the smoothing prior rather than the
data, so **`stiffness > 0` is required for `n_points > 1`** (enforced in
`solve_log_tc`) to keep the Hessian positive-definite and every $z_i$ finite — a lone
data term $I_i e^{-z_i}$ would otherwise drive $T_c\to\infty$. With positive stiffness
the PD tridiagonal Hessian keeps the solve well-posed and an empty segment's $T_c$
depends on its neighbours and on $I_i$.

## Options considered

1. **Port v0's SLSQP over log Tc.** Rejected: retains a general-purpose numerical
   search with optimizer-dependent local optima; the constant-$T_c$ case already
   showed the numerical search landing on wrong values.
2. **Newton in $x=1/T_c$ (intermediate v1).** Convex and exact with a tridiagonal
   Hessian, but the smoothing penalty $(x_{i+1}-x_i)^2$ is scale-dependent and the
   step needs a positivity cap to keep $x_i>0$.
3. **Newton in $z=\ln T_c$, equal-width boundaries (chosen).** Convex and exact with
   the same tridiagonal Hessian, plus scale-independent smoothing and unconstrained
   positivity. The data term becomes non-quadratic (exponential), so Newton iterates
   under an Armijo line search rather than converging in one step. Boundaries are
   uniform rather than merger-quantile (see [above](#equal-width-segment-boundaries));
   empty segments are handled by requiring `stiffness > 0`.

## Impact

- **Constant $T_c$ is unified as the one-segment case of this solve.** A constant
  $T_c$ is `optimize_skyline` with `n_points = 1`, where the smoothing is
  inert and the decoupled optimum is the closed form $T_c^{*}=I/M$. There is now a
  single coalescent optimizer. A whole-tree degeneracy guard (`m_tot > 0` and
  positive finite `i_tot`) lives in `optimize_skyline` and is shared by both cases:
  it errors on a tree with no time span or no mergers rather than letting the
  per-segment pooled fallback silently return $T_c = 1$.
- Skyline estimates can differ from v0. The solver converges when the largest entry of its Newton step $-H^{-1} g$ falls below the tolerance: the step measures the remaining distance to the optimum in $\ln T_c$ and does not depend on the scale of the cost, while a gradient test passes at the start for an empty segment under weak smoothing, whose gradient and curvature are both of the size of the stiffness (Nocedal and Wright, Numerical Optimization, 2nd ed., sections 3.3 and 6.1). When the decrease that the step predicts, $-g^\top \Delta z$, is below the rounding error of the cost, the solver takes the full Newton step, because the cost cannot measure the decrease and Newton steps converge quadratically near the optimum. Otherwise the line search accepts the first trial step, from the full step down to $10^{-12}$ of it, that moves $\ln T_c$ and meets the Armijo condition. The solver stops without convergence when no trial step meets the condition (a stall) or at its iteration limit (100); in both cases it tests the step once more at the last iterate. A fit that still misses the tolerance is unfinished: the run warns once, the coalescent outputs mark it with `converged: false`, and they leave out its confidence band.
- The stiffness parameter penalizes adjacent $\ln T_c$ differences
  (log-fold-changes), so it is dimensionless and scale-independent. Its numeric
  scale differs from the intermediate $1/T_c$ implementation; the CLI default is
  retained at `2.0` and reinterpreted on the log scale.
- Boundary out-of-domain evaluation still uses constant extrapolation
  ([kb/issues/N-coalescent-skyline-extrapolation-policy-undecided.md](../issues/N-coalescent-skyline-extrapolation-policy-undecided.md)).
