# Chapter 5: Supporting optimizations

Previous: [Chapter 4: Outer loops](4-outer-loops.md) | Next: [Chapter 6: The argmin crate](6-argmin-crate.md)

Beyond branch lengths (Chapter 2) and skyline (Chapter 3), TreeTime performs several supporting optimizations. Each has different structure and optimizer requirements.

## Root-split optimization

Finding the optimal position along an edge to place the tree root. Minimizes the score of the clock regression as a function of position `x in [0, 1]`.

In v1 the score is a quadratic function of the position. `fn optimize_exact()` ([packages/treetime/src/reroot/edge_search.rs#L84-L112](../../../packages/treetime/src/reroot/edge_search.rs#L84-L112)) evaluates it at both ends and in the middle, and takes the minimum of the parabola, or the better end when the parabola is flat or its minimum lies outside the edge.

v0 uses `scipy.optimize.minimize_scalar(method='bounded')` with a 6-point grid pre-search: [treetime/treeregression.py#L385-L414](https://github.com/neherlab/treetime/blob/master/treetime/treeregression.py#L385-L414).

## Coalescent Tc optimization

Finding the constant coalescent time scale Tc that maximizes the total coalescent likelihood. v1 uses the closed form `Tc = I / M`, where `I` is the integral of the number of lineage pairs over time and `M` the number of mergers. It is the skyline with one segment ([kb/decisions/coalescent-analytic-tc-optimization.md](../../decisions/coalescent-analytic-tc-optimization.md)). v0 minimizes over `log(Tc)` with Brent's method.

## Polytomy resolution

Mutation-conditioned stochastic coalescent sampling creates internal nodes without a scalar optimizer. The sampler integrates event hazard across lineage arrivals and changes in the coalescent rate. It can leave a residual polytomy when the available time window ends. v0 also has a greedy Brent path, which it deprecates.

<a id="cite-1"></a>[Lewis, Holder, and Holsinger 2005](https://doi.org/10.1080/10635150590924208) [[1](#ref-1)] describe the star tree paradox for Bayesian resolution. TreeTime's stochastic event generator is not a calibrated posterior over resolved and unresolved topologies; such a model requires a separate target distribution.

## HPD interval computation

Finding the highest posterior density region containing a specified fraction of probability mass. The algorithm searches the density level at which the enclosed mass equals the target fraction.

This is a 1D root-finding problem. v1 brackets the level between the levels of the posterior grid and solves it with argmin's `BrentRoot` ([packages/treetime/src/timetree/max_posterior_region.rs#L523-L544](../../../packages/treetime/src/timetree/max_posterior_region.rs#L523-L544)). v0 minimizes the squared difference of the masses with Brent's method.

<a id="cite-2"></a>[Hyndman 1996](https://doi.org/10.1080/00031305.1996.10474359) [[2](#ref-2)] established the threshold-based framework. <a id="cite-3"></a>[Chen and Shao 1999](https://doi.org/10.1080/10618600.1999.10474802) [[3](#ref-3)] developed the sorted-sample method used in BEAST/Tracer.

## GTR parameter estimation

Inferring substitution model parameters (rate matrix W, frequencies pi, rate mu) from observed mutation counts. TreeTime uses a fixed-point iteration: alternating closed-form updates of W, pi, and mu until convergence. The updates resemble the M-step of <a id="cite-4"></a>[Holmes and Rubin 2002](https://doi.org/10.1006/jmbi.2002.5405) [[4](#ref-4)]. The first fit of v1 counts the substitutions of the Fitch reconstruction as hard assignments. Later fits, in each round of `timetree` and in `mugration`, count with posterior expectations of the marginal reconstruction. v1 code: `fn infer_gtr_group()` ([packages/treetime/src/gtr/infer_gtr/common.rs](../../../packages/treetime/src/gtr/infer_gtr/common.rs)).

Other tools use different approaches:

- RAxML-NG, PAML: quasi-Newton (BFGS) joint optimization of all rate + frequency parameters
- PhyML: cyclic coordinate descent (Brent per parameter)
- XRate: EM with full posterior sufficient statistics

The closed-form updates need no optimizer crate. The overall rate alone is a 1D problem, which v1 solves with Brent's method ([Chapter 6](6-argmin-crate.md)).

## Relaxed clock

Computing per-branch rate multipliers (gamma) via an autocorrelated model with quadratic penalty. The penalty has three terms: slack (deviation from mean rate), stiffness (mismatch between rescaled branch length and observed mutations), and coupling (rate difference between parent and child).

The two-pass algorithm (postorder coefficient accumulation, preorder gamma computation) solves the optimization in O(n) time with no iteration. Each gamma is computed analytically as `max(0.1, -0.5 * k1 / k2)`.

TreeTime's coupling penalty `(gamma_parent - gamma_child)^2` is the Gaussian analog of the lognormal prior in <a id="cite-5"></a>[Thorne, Kishino, and Painter 1998](https://doi.org/10.1093/oxfordjournals.molbev.a025892) [[5](#ref-5)]. Setting coupling=0 recovers an uncorrelated model (<a id="cite-6"></a>[Drummond et al. 2006](https://doi.org/10.1371/journal.pbio.0040088) [[6](#ref-6)]).

## Optimizer calls of v0

The `scipy.optimize` calls of v0 and their counterparts in v1:

| v0 location | scipy method | Purpose | v1 method |
| :-- | :-- | :-- | :-- |
| [gtr.py#L881](../../../packages/legacy/treetime/treetime/gtr.py#L881) | `minimize_scalar` (brent) | Branch length | Brent or Newton-Raphson ([Chapter 2](2-branch-length-optimization.md)) |
| [merger_models.py#L272](../../../packages/legacy/treetime/treetime/merger_models.py#L272) | `minimize_scalar` (brent) | Constant Tc | Closed form |
| [merger_models.py#L318](../../../packages/legacy/treetime/treetime/merger_models.py#L318) | `minimize` (SLSQP) | Skyline Tc(t) | Convex Newton ([Chapter 3](3-coalescent-skyline.md)) |
| [treeregression.py#L410](../../../packages/legacy/treetime/treetime/treeregression.py#L410) | `minimize_scalar` (bounded) | Root position | Closed form |
| [clock_tree.py#L1220](../../../packages/legacy/treetime/treetime/clock_tree.py#L1220) | `minimize_scalar` (brent) | HPD interval | `BrentRoot` |
| [treetime.py#L753](../../../packages/legacy/treetime/treetime/treetime.py#L753) | `minimize_scalar` (bounded) | Greedy polytomy merge time | None, stochastic resolution only |
| [treeanc.py#L1693](../../../packages/legacy/treetime/treetime/treeanc.py#L1693) | `minimize_scalar` (brent) | Overall rate of the substitution model | Brent (`fn search_sqrt_rate()` in [packages/treetime/src/gtr/refinement.rs](../../../packages/treetime/src/gtr/refinement.rs)) |

## References

1. <a id="ref-1"></a> Lewis, Paul O., Mark T. Holder, and Kent E. Holsinger. 2005. "Polytomies and Bayesian Phylogenetic Inference." _Syst. Biol._ 54(2):241-253. https://doi.org/10.1080/10635150590924208 [↩](#cite-1)
2. <a id="ref-2"></a> Hyndman, Rob J. 1996. "Computing and Graphing Highest Density Regions." _The American Statistician_ 50(2):120-126. https://doi.org/10.1080/00031305.1996.10474359 [↩](#cite-2)
3. <a id="ref-3"></a> Chen, Ming-Hui, and Qi-Man Shao. 1999. "Monte Carlo Estimation of Bayesian Credible and HPD Intervals." _J. Comput. Graph. Stat._ 8(1):69-92. https://doi.org/10.1080/10618600.1999.10474802 [↩](#cite-3)
4. <a id="ref-4"></a> Holmes, Ian, and Gerald M. Rubin. 2002. "An Expectation Maximization Algorithm for Training Hidden Substitution Models." _J. Mol. Biol._ 317(5):753-764. https://doi.org/10.1006/jmbi.2002.5405 [↩](#cite-4)
5. <a id="ref-5"></a> Thorne, Jeffrey L., Hirohisa Kishino, and Ian S. Painter. 1998. "Estimating the Rate of Evolution of the Rate of Molecular Evolution." _Mol. Biol. Evol._ 15(12):1647-1657. https://doi.org/10.1093/oxfordjournals.molbev.a025892 [↩](#cite-5)
6. <a id="ref-6"></a> Drummond, Alexei J., Simon Y. W. Ho, Matthew J. Phillips, and Andrew Rambaut. 2006. "Relaxed Phylogenetics and Dating with Confidence." _PLoS Biology_ 4(5):e88. https://doi.org/10.1371/journal.pbio.0040088 [↩](#cite-6)
