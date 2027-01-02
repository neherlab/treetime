# Separate profiled construction gains from downstream partition effects

The [implementation report](../reports/2027-01-01-profiled-parsimony-clean-implementation-and-validation.md) covers the initial builder comparisons. Use the [scaling benchmark](../proposals/tree-builder-scaling-and-ground-truth.md) for the remaining comparisons.

> [!IMPORTANT]
> **Investigation required.** Cross uniform and directed construction with use of a hypervariable class during construction and during downstream fitting. Discover the columns once per input and freeze them across trees. Compare starts before likelihood SPR, then measure time to matched quality with identical final scoring. Report censored runs, seeds, input identities and topology recovery where truth is known.

Compare clean simulations, accelerated evolution along branches and independently scattered tip errors at selected columns. Keep the underlying tree and clean alignment paired. The accelerated class retains tree signal and cannot establish robustness to independent errors.

> [!IMPORTANT]
> **Decision required.** Evaluate whether to retain uniform costs by default or enable directed costs, accounting for runtime, accuracy and sensitivity to the frozen layout.
