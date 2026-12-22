# Root-position curvature uses the full distance between probes as the step

In [`TreeRegression.find_best_root()`](../../packages/legacy/treetime/treetime/treeregression.py#L355-L382), v0 extends the fitted slope and intercept Hessian by a row and column for the root split. The diagonal entry for the split divides the second difference of the score by the **square of the distance between the two probes**.

## Evidence

- **Step size**: For an interior split $x$, let $h$ be the distance from $x$ to either probe, and let $C$ be the fitted score. The central second difference is $[C(x+h)-2C(x)+C(x-h)]/h^2$. The code sets $h=0.001$ but divides by $(2h)^2$. This gives one quarter of that estimate. When the code clamps a probe the steps can be unequal, so the factor of four need not hold
- **Quadratic check**: For $C(x)=x^2$, the numerator is $2h^2$. The expression in v0 gives $1/2$ rather than the exact curvature $2$. The [regression score and its other Hessian entries](../../packages/legacy/treetime/treetime/treeregression.py#L39-L57) use the usual second derivative of the half squared error

## Effect

The split has zero cross terms in this matrix. When the matrix is invertible and the probes are symmetric, the split variance from its inverse is four times the one from the central second difference. This scaling alone does not change the selected root or the slope and intercept block.

v1 reports a [Gaussian root-time uncertainty](../../packages/treetime/src/clock/gaussian.rs#L160-L165). It does not invert a Hessian for the split position on an edge. See [kb/algo/unimplemented.md](../algo/unimplemented.md#numerical-hessian-for-root-position).
