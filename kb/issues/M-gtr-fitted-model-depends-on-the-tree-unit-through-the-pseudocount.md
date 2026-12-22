# The fitted GTR model depends on the unit of the tree through the pseudocount

The Fitch GTR fit of `infer` adds its pseudocount `pc` to dwell times, which have the unit of the branch lengths. The fitted W, π and μ of `infer` therefore can change when every branch length is multiplied by a constant, while a named model with fixed parameters does not. `ancestral` and `homoplasy` estimate μ by maximum likelihood afterwards, so their μ follows the tree unit, but W and π keep the dependence.

## What is in place

- **Rate update**: μ = (Σ n_ij + pc) / (Σ_i (π W)_i T_i + pc) in `fn infer_gtr_group()` ([packages/treetime/src/gtr/infer_gtr/common.rs#L131-L133](../../packages/treetime/src/gtr/infer_gtr/common.rs#L131-L133), first estimate at [#L81](../../packages/treetime/src/gtr/infer_gtr/common.rs#L81)). The dwell times T_i are sums of branch lengths, so μ T is not invariant under T -> k T
- **Unshared exchange rates before normalization**: W_ij = (n_ij + n_ji + 2 pc) / μ / (π_i T_j + T_i π_j + TINY_NUMBER + 2 pc) ([#L96-L99](../../packages/treetime/src/gtr/infer_gtr/common.rs#L96-L99)) adds `pc` to dwell times directly
- **Frequencies**: the π update uses μ W T ([#L105-L130](../../packages/treetime/src/gtr/infer_gtr/common.rs#L105-L130)) and inherits the dependence of μ
- **Measured substitution counts**: this comparison does not isolate the pseudocount. On the time trees and the divergence trees of `data/dengue/20` and `data/ebola/362`, `ancestral` with `infer` reconstructs substitution counts within about 0.07% of each other ([kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy))

> [!IMPORTANT]
> **Decision required.** Make the pseudocount independent of the branch-length scale, for example by scaling the dwell-time term of the pseudocount with the total or mean branch length of the tree, or keep the fit as it is. The change alters the fitted model of every command that fits `infer` (`ancestral`, `homoplasy`, `optimize`, `timetree`, `prune`), with new reference values in their tests.

## Validation

- If the fit is made scale-independent, `infer` fitted on branch lengths b and k b gives the same W and π, and μ(b) = k μ(k b), for k from 1e-6 to 1e6

## Related

- [kb/algo/gtr.md](../algo/gtr.md#fitch-gtr-inference) - the Fitch GTR fit
