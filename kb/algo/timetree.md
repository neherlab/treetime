# Timetree Inference Algorithms

## Belief Propagation

Two-pass message passing for time inference on the phylogenetic tree (<a id="cite-1"></a>[Pearl 1988](https://doi.org/10.1016/C2009-0-27609-4) [[1](#ref-1)]). The backward pass convolves and multiplies child distributions from leaves toward the root. The forward pass divides and convolves parent distributions from root toward leaves, refining each node's time estimate with information from the rest of the tree.

v1: [`packages/treetime/src/timetree/inference/backward_pass.rs`](../../packages/treetime/src/timetree/inference/backward_pass.rs), [`packages/treetime/src/timetree/inference/forward_pass.rs`](../../packages/treetime/src/timetree/inference/forward_pass.rs).
v0: [`packages/legacy/treetime/treetime/node_interpolator.py`](../../packages/legacy/treetime/treetime/node_interpolator.py).

- `fn run_timetree` [packages/treetime/src/timetree/inference/runner.rs#L52](../../packages/treetime/src/timetree/inference/runner.rs#L52): runs one time inference. Its inputs are `struct TimeInferenceInputs` [packages/treetime/src/timetree/inference/runner.rs#L167-L181](../../packages/treetime/src/timetree/inference/runner.rs#L167-L181) and an optional coalescent prior. The input `posterior_summaries` (`struct PosteriorSummaries` [packages/treetime/src/timetree/inference/result.rs#L145-L148](../../packages/treetime/src/timetree/inference/result.rs#L145-L148)) requests the per-node summaries that later readers need: the maximum posterior regions of the confidence intervals and the survival functions of the expected coalescent lineage counts
- `fn derive_bad_branches` call [packages/treetime/src/timetree/inference/runner.rs#L105](../../packages/treetime/src/timetree/inference/runner.rs#L105): derives the bad-branch flags from the date constraints and the leaf flags
- Branch likelihoods [packages/treetime/src/timetree/inference/runner.rs#L107-L125](../../packages/treetime/src/timetree/inference/runner.rs#L107-L125): one per edge, from the input branch lengths or from the marginal reconstruction
- Passes [packages/treetime/src/timetree/inference/runner.rs#L127-L152](../../packages/treetime/src/timetree/inference/runner.rs#L127-L152): the backward pass runs first, then the forward pass, each as one tree scan. The forward pass consumes the backward output and gives each posterior grid to a per-node summary function, `fn NodePosterior::summarize()` [packages/treetime/src/timetree/inference/result.rs#L116-L141](../../packages/treetime/src/timetree/inference/result.rs#L116-L141); each grid is freed when the last child of its node has read it
- `struct TimeInference` [packages/treetime/src/timetree/inference/result.rs#L76-L82](../../packages/treetime/src/timetree/inference/result.rs#L76-L82): the result, with one map per role: bad-branch flags, branch likelihoods, and node posteriors, the log marginal likelihood of the node times, and the summaries that the posteriors hold
- `struct NodePosterior` [packages/treetime/src/timetree/inference/result.rs#L106-L113](../../packages/treetime/src/timetree/inference/result.rs#L106-L113): the likely time, the committed time, the contradicted flag, the time bounds of the posterior grid, the maximum posterior region, and the compact survival function of one node. It holds no posterior grid
- Every input of a call comes from its arguments. No value from a previous call enters the next call
- `propagate_distributions_backward()` (`#propagate_distributions_backward`) [packages/treetime/src/timetree/inference/backward_pass.rs](../../packages/treetime/src/timetree/inference/backward_pass.rs): a bad node (outlier or dateless leaf, or an undated node whose children are all bad) sends no message, so it does not constrain its parent's time; multiplies each node's fixed input date constraint into the combined child messages. A node without child messages and without a date has no subtree distribution
- `propagate_distributions_forward()` (`#propagate_distributions_forward`) [packages/treetime/src/timetree/inference/forward_pass.rs](../../packages/treetime/src/timetree/inference/forward_pass.rs): the posterior of a node without subtree distribution is the message from its parent alone, as in v0 (`clock_tree.py#L890-L891`), times the leaf factor of a coalescent prior; otherwise the parent posterior divided by this node's message, convolved across the edge and multiplied by the subtree distribution

What separates a leaf from an internal node here is not that it is a leaf but whether its date is exact. A node given an exact date is pinned to it: the forward pass does not refine it and does not project it onto the parent time. Every other node (internal, or a leaf whose date is a range or missing) has its time inferred: the forward pass multiplies the message from the parent into its subtree distribution, which for a leaf is its date range, or uses the message alone for an undated leaf. A tip that the clock filter flags is a bad branch, and neither pass applies its date, so it is placed like an undated leaf. v0 follows the same rule: its forward pass skips only nodes with a delta date constraint that are not bad branches ([packages/legacy/treetime/treetime/clock_tree.py#L792-L796](../../packages/legacy/treetime/treetime/clock_tree.py#L792-L796)), gives an unconstrained leaf the message from its parent ([packages/legacy/treetime/treetime/clock_tree.py#L889-L891](../../packages/legacy/treetime/treetime/clock_tree.py#L889-L891)), and applies no date constraint to a bad branch.

- Both passes take the date of a node from `fn applied_date_constraint()` [packages/treetime/src/timetree/inference/bad_branches.rs](../../packages/treetime/src/timetree/inference/bad_branches.rs). The input date is held apart from the posterior and multiplied in again by every backward pass, so a refined posterior never returns to its parent as an independent observation
- The clock regression and the clock filter read the input date of each dated leaf, not its inferred time, so the fit does not use the dates that it helped to infer. Inside the refinement loop, undated tips still enter the fit with their inferred dates ([kb/issues/M-timetree-clock-update-regresses-undated-tips-on-inferred-dates.md](../issues/M-timetree-clock-update-regresses-undated-tips-on-inferred-dates.md))
- When the message from the parent and the date range of a node do not overlap on the grid, the product is empty; the forward pass then keeps the input date of the node, flags it as contradicted, and reports the count once per pass (`--verbosity=debug` names the nodes). In exact arithmetic the two always overlap, so an empty product comes from grid truncation or a collapse to a point

- The likely time of a node is the mode of its posterior, and of the root the posterior median ([kb/decisions/timetree-root-time-at-posterior-median.md](../decisions/timetree-root-time-at-posterior-median.md)). `fn committed_time()` [packages/treetime/src/timetree/inference/forward_pass.rs](../../packages/treetime/src/timetree/inference/forward_pass.rs) commits the later of the likely time and the committed time of the parent for every node without an exact date, because independent modes can put a child before its parent: near-identical sequences give a broad branch distribution, and the message from dated tips below then dominates. v0 commits the modes as they are. The projection is not an approved decision ([kb/issues/M-timetree-marginal-node-times-can-violate-topology.md](../issues/M-timetree-marginal-node-times-can-violate-topology.md))

### Graphs with several parents

On a graph of segment trees ([kb/algo/graph.md](graph.md#edge-scopes)) a node can have several parents, one per group of segments, and the undirected graph has loops. The passes stay node-local, as loopy belief propagation (<a id="cite-14"></a>[Koller and Friedman 2009](https://mitpress.mit.edu/9780262013192/probabilistic-graphical-models/) [[14](#ref-14)]):

- `fn propagate_distributions_backward_on_graph` [packages/treetime/src/timetree/inference/backward_pass.rs](../../packages/treetime/src/timetree/inference/backward_pass.rs): a node sends one message per parent edge (`NodeBackward::to_parents`). The message to parent `i` is the subtree distribution convolved across the edge, the subtree alone with `ParentMessages::ChildrenOnly` (default). With `ParentMessages::AllEdges` (`--cross-parent-messages`) it is multiplied by the downward messages that the other parents sent in the previous sweep; these carry little information in practice and slow convergence, so they are off by default. The log marginal likelihood sums over the roots of the graph; on a graph with loops it is not exact
- `fn propagate_distributions_forward_on_graph` [packages/treetime/src/timetree/inference/forward_pass.rs](../../packages/treetime/src/timetree/inference/forward_pass.rs): a node with one parent runs the tree step. A node with several parents multiplies its subtree distribution with the normalized downward message of each parent (the parent posterior divided by this node's message to it, convolved across the edge). An exact date stays fixed. For an inferred date, the committed time is at least the latest available parent time ([packages/treetime/src/timetree/inference/forward_pass.rs#L297-L303](../../packages/treetime/src/timetree/inference/forward_pass.rs#L297-L303)). When the parent messages and the subtree distribution leave no time with any probability, the node takes its subtree distribution alone, and the pass names these nodes in one warning. The pass also returns the downward message of every edge, which the next backward sweep reads
- `fn sweep_time_passes` [packages/treetime/src/timetree/inference/runner.rs](../../packages/treetime/src/timetree/inference/runner.rs): runs backward and forward passes until the largest change of a likely node time is at most 10^-4 of the date span, at most 20 sweeps, with a warning when the limit is reached. A graph without nodes of several parents, and `ChildrenOnly`, take one sweep, because the backward pass then does not read the previous sweep

On a polytree the backward and forward passes with `AllEdges` give the exact marginals after two sweeps; on graphs with loops they are approximate. The tests against exact posteriors on a grid ([`packages/treetime/src/timetree/inference/__tests__/test_reassortment_passes.rs`](../../packages/treetime/src/timetree/inference/__tests__/test_reassortment_passes.rs)) give a CDF error of about 10^-4 on a polytree and 0.003 to 0.005 on a loop with `AllEdges`, and 0.05 to 0.08 with `ChildrenOnly`.

`fn run_segment_timetree` [packages/treetime/src/timetree/segments.rs](../../packages/treetime/src/timetree/segments.rs) is the pipeline of `timetree --segment-trees`: joint branch-length optimization over the segments with topology fixed ([kb/algo/optimization.md](optimization.md)), then `--max-iter` refinement rounds at the fixed clock rate, each a time inference followed by a marginal reconstruction and a model update at the damped clock branch lengths ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)), then the final time inference with the confidence regions and a last marginal reconstruction on the undamped clock lengths of the final dates ([kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](../decisions/timetree-final-reconstruction-on-the-written-dates.md)). The rounds matter on segment graphs: optimize fixes only the sum of the two edges below a segment root, and the clock lengths settle the split. Limitations: [kb/issues/M-timetree-segment-graphs-fixed-clock-only.md](../issues/M-timetree-segment-graphs-fixed-clock-only.md). On simulated reassortment graphs (80 tips over 4 years, four segments, fixed true rate, trees without pass-through nodes), the dates have a bias below 0.14 years and an RMSE of 0.2 to 0.64 years, and the 90% regions cover 85% to 91% of the true dates; the largest errors, 6 to 7 years, sit near the roots of the graph.

---

## ML Branch-Length Pre-Step

Before time inference, the timetree pipeline with marginal branch lengths runs one pass of per-edge ML branch-length optimization before and one after rerooting to seed the belief propagation with better branch lengths than raw input values. This matches v0's `optimize_tree(max_iter=1)` calls (<a id="cite-3"></a>[Sagulenko, Puller, and Neher 2018](https://doi.org/10.1093/ve/vex042) [[3](#ref-3)], pipeline description).

v1: `fn optimize_branch_lengths` [packages/treetime/src/timetree/pre_loop.rs#L398-L424](../../packages/treetime/src/timetree/pre_loop.rs#L398-L424), called through `fn ml_optimize` [packages/treetime/src/timetree/pre_loop.rs#L113-L153](../../packages/treetime/src/timetree/pre_loop.rs#L113-L153) from `fn reroot_before_filter` and `fn run_pre_loop`.
v0: `optimize_tree(max_iter=1)` in [`packages/legacy/treetime/treetime/treetime.py`](../../packages/legacy/treetime/treetime/treetime.py) at lines 243 and 266.

The pre-step gathers the per-edge contributions of the marginal reconstruction and calls `fn optimize_edge_lengths`, with a zero indel rate when indels are off [packages/treetime/src/timetree/pre_loop.rs#L410-L419](../../packages/treetime/src/timetree/pre_loop.rs#L410-L419). It uses the `Brent` method (matching v0's Brent in sqrt(t) space) and damps the new lengths against the old ones (`TIMETREE_PRE_STEP_DAMPING`).

---

## Branch Length Distributions

Computes per-edge time distributions from partition contributions, clock rate, and gamma rate multiplier. This is a TreeTime-specific transformation that converts the branch-length likelihood (from sequence data) into a time-domain distribution suitable for belief propagation.

v1: [`packages/treetime/src/timetree/inference/branch_length_likelihood.rs`](../../packages/treetime/src/timetree/inference/branch_length_likelihood.rs).

- `compute_branch_length_distribution()` (`#compute_branch_length_distribution`) [packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L18-L81](../../packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L18-L81): evaluates the Poisson indel log-likelihood alongside the substitution log-likelihood on the grid (matching `optimize_edge_lengths()`), then converts the branch-length grid to a time grid using the argument `branch_rate` (the clock rate times `gamma`), where `gamma > 1` means faster evolution (shorter time for same substitutions)

### Input branch lengths

With `--branch-length-mode=input`, the branch-length likelihood of an edge comes from its input branch length alone, as in v0's `BranchLenInterpolator` input mode.

v0: `BranchLenInterpolator.__init__()` (`#BranchLenInterpolator`) in [`packages/legacy/treetime/treetime/branch_len_interpolator.py#L64-L102`](../../packages/legacy/treetime/treetime/branch_len_interpolator.py#L64-L102).
v1: `InputBranchModel` and `InputBranchLikelihood` in [`packages/treetime/src/timetree/inference/input_branch_length.rs`](../../packages/treetime/src/timetree/inference/input_branch_length.rs), used by `create_branch_distributions_input_mode()` in [`packages/treetime/src/timetree/inference/runner.rs`](../../packages/treetime/src/timetree/inference/runner.rs).

- **Short branches** (Poisson regime, input length $\ell < 0.05$): for candidate branch length $x$ and sequence length $L$, the negative log-likelihood up to an additive constant is $L[x-\ell\ln(x+\varepsilon)]$, with $\varepsilon=10^{-3}/L$ (v0 `MIN_BRANCH_LENGTH` times one mutation) to keep the logarithm finite
- **Long branches** (Gaussian regime, $\ell \ge 0.05$): let $p_0=1-\sum_i\pi_i^2$, $\ell'=\ell+1/L$, and $z=\exp(\ell'/p_0)$. The variance is $\sigma^2=p_0(z-1)[z-p_0(z-1)]/L$. The cost is $\min\left(\tfrac{(\ell-x)^2}{2\sigma^2},\ 100+\tfrac{|\ell-x|}{\sigma_t}\right)$ with $\sigma_t=\sqrt{\sigma^2+10^{-3}/L}$: quadratic near $\ell$, linear beyond about $15\sigma$, which limits the penalty of a branch that conflicts with the clock
- **Model**: $\pi$ is the equilibrium frequency vector of the run's model: the `--model` GTR; for `infer`, the model fitted from Fitch counts with an alignment, and JC69 without one, as v0. Several alignments give the site-weighted mean of $p_0$. The run writes these models with `--output-model`, with their rates scaled to a site-weighted mean of 1
- **Grid**: v0 samples a nonuniform grid of 125 points up to 4 substitutions per site. v1 samples a uniform grid of branch lengths from 0, converted to times by the branch rate (clock rate times the edge's relative rate). The step is a tenth of the width: $\sigma$ for the Gaussian cost, $\sqrt{\max(\ell,1/L)/L}$ for the Poisson cost. The grid has at least 300 points (`GRID_POINTS`) and at most the grid point limit (`--max-grid-points`). The left side is a hard edge at length 0; the right side continues with a linear tail of the cost's slope at the grid end. There is no trim to a mass window
- **Grid reach**: the Gaussian grid ends where the cost turns linear, at $\ell + \sigma^2\big(1/\sigma_t + \sqrt{1/\sigma_t^2 + 200/\sigma^2}\big)$, so the tail with v0's slope $1/\sigma_t$ is exact beyond it. The Poisson grid ends where the cost is 100 nats above its minimum (a Brent root search above the peak $\max(\ell - \varepsilon, 0)$); the linear tail beyond it underestimates the convex cost ([kb/issues/M-timetree-input-branch-likelihood-grid-diverges-from-v0.md](../issues/M-timetree-input-branch-likelihood-grid-diverges-from-v0.md))
- **First Poisson cell**: the term $\ell L\ln(x+\varepsilon)$ curves on the scale $\varepsilon$, far below the grid step, so the first cell follows the exact cost through the edge cell law `BoundaryBehavior::HardEdgeCell` (origin at the offset $\varepsilon$ below length 0, exponent $\ell L$) instead of a straight line. For $\ell L < 1$ the cost has its minimum inside this cell. The other cells are linear: the error is at most $\ell L/(8i^2)$ nats in Poisson cell $i \ge 1$ and $h^2/(8\sigma^2) = 1.25 \cdot 10^{-3}$ nats for the Gaussian cost. See [kb/decisions/timetree-input-branch-likelihood-first-cell-and-bounds.md](../decisions/timetree-input-branch-likelihood-first-cell-and-bounds.md)

---

## Kingman Coalescent

The Kingman coalescent (<a id="cite-2"></a>[Kingman 1982](<https://doi.org/10.1016/0304-4149(82)90011-4>) [[2](#ref-2)]) provides a prior on node times. With $k(t)$ lineages and coalescent time scale $T_c(t)$, the total merger rate is $\lambda(t)=k(t)(k(t)-1)/(2T_c(t))$ and the per-lineage rate is $\kappa(t)=(k(t)-1)/(2T_c(t))$.

v1 works in decimal calendar years with the expected lineage count $\bar k(t)$ of the node posteriors (`LineageExpectation`) instead of the count at point times, and applies the Kingman density as a mean-field prior, one factor per node (`CoalescentPrior`). The same expectation gives the $T_c$ fit, the polytomy merger rates, the reported coalescent log-likelihood and the convergence trace. Formulas, normalization, and statistics: [kb/algo/coalescent.md](coalescent.md).

v1: [`packages/treetime/src/coalescent/mean_field.rs`](../../packages/treetime/src/coalescent/mean_field.rs).
v0: [`packages/legacy/treetime/treetime/merger_models.py`](../../packages/legacy/treetime/treetime/merger_models.py).

The backward pass combines every child message before applying the node's prior term on the completed distribution's existing coordinates, in negative-log space. A leaf applies its factor $f_v$ to its own subtree distribution, which is both the evidence the forward pass combines into the tip posterior and the message the leaf sends to its parent, so the factor enters the tip posterior once and the parent once. Each pass starts again from the date constraints, so repeated passes do not compound it. A tip whose date is a range gets a grid over the range before the factor is applied, so the factor is evaluated across the range and not only at its ends. The grid has the spacing of the lineage-expectation grid, between 2 and `GRID_POINTS` points, so a short range does not force a fine spacing onto the convolution along its edge.

The init phase seeds $\bar k(t)$ from the Gaussian node-time marginals at the regression rate, infers the node times once under that prior and rebuilds $\bar k(t)$ from their posteriors; it is then held fixed, and rebuilt only after a round in which polytomy resolution changed the topology, because deriving the prior from the times it is used to infer makes the loop chase a receding target. $T_c$ and the reported coalescent likelihood keep reading the current posteriors. See [kb/decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md](../decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md).

---

## Tc Optimization

`coalescent_timescale()` (`#coalescent_timescale`) [packages/treetime/src/timetree/coalescent_timescale.rs#L14](../../packages/treetime/src/timetree/coalescent_timescale.rs#L14) estimates a constant $T_c$ as the one-segment skyline: it calls `optimize_skyline()` with `n_points = 1`, whose optimum is the closed form $T_c^{*}=I/M$ from the expected pair-rate integral $I$ and expected merger count $M$ of the posteriors (`LineageExpectation::segment_statistics`). v0 minimizes its edge-based cost over $\ln T_c$ from the bracket [-20, 2] with Brent's method (<a id="cite-4"></a>[Brent 1973](https://maths-people.anu.edu.au/brent/pub/pub011.html) [[4](#ref-4)]; `Coalescent.optimize_Tc()` in [`packages/legacy/treetime/treetime/merger_models.py`](../../packages/legacy/treetime/treetime/merger_models.py)).

The init phase fits $T_c$ to the seed expectation, and with `--coalescent opt` or `--coalescent skyline` every refinement round fits it again to the current posteriors before the round starts (`fn round_models()` in [`packages/treetime/src/timetree/refinement_loop.rs`](../../packages/treetime/src/timetree/refinement_loop.rs)), in skyline mode with all segments. Without a coalescent prior, polytomy resolution keeps the constant $T_c$ of the init phase. A fixed $T_c$ in substitutions per site is converted to years with the clock rate of each round. v0 uses a constant $T_c$ in all iterations but the last ([kb/issues/M-timetree-skyline-timing-v0-divergence.md](../issues/M-timetree-skyline-timing-v0-divergence.md)).

---

## Skyline Coalescent

Piecewise-varying Tc(t) estimation with smoothness regularization, extending the constant-Tc coalescent to capture population size changes over time.

The classic skyline plot (<a id="cite-5"></a>[Pybus, Rambaut, and Harvey 2000](https://doi.org/10.1093/genetics/155.3.1429) [[5](#ref-5)]) estimates a step function for N_e(t) from inter-coalescent intervals. The MLE per interval is `N_hat_k = C(k) * w_k` where C(k) = k(k-1)/2 is the number of lineage pairs and w_k is the interval duration. This is noisy because each interval has at most one coalescent event.

The Bayesian skyline plot (<a id="cite-6"></a>[Drummond et al. 2005](https://doi.org/10.1093/molbev/msi103) [[6](#ref-6)]) reduces noise by grouping neighboring coalescent events into segments with shared N*e parameters, using an autocorrelated exponential prior linking adjacent population sizes. The skyride (<a id="cite-7"></a>[Minin, Bloomquist, and Suchard 2008](https://doi.org/10.1093/molbev/msn090) [[7](#ref-7)]) replaces grouping with a Gaussian Markov Random Field (GMRF) prior that penalizes changes per unit time: `pi(gamma|tau) ~ tau^((m-1)/2) * exp(-tau/2 _ sum((gamma_{k+1} - gamma_k)^2 / delta_k))` where tau is a global precision parameter and delta_k are time-aware weights.

TreeTime's skyline implementation uses a smoothness penalty similar to the GMRF but finds the optimum by Newton steps rather than MCMC:

`optimize_skyline()` (`#optimize_skyline`) [packages/treetime/src/coalescent/skyline.rs#L15](../../packages/treetime/src/coalescent/skyline.rs#L15) minimizes, over $z_i=\ln T_{c,i}$ on equal segments of the span of the expected lineage counts,

```
cost = sum_i (I_i exp(-z_i) + M_i z_i) + stiffness / 2 * sum_i (z_{i+1} - z_i)^2
```

with $I_i$, $M_i$ the expected pair-rate integral and merger count of segment $i$ (`LineageExpectation::segment_statistics`). The data term is the negative expected complete-data log-likelihood; the stiffness term penalizes rapid changes in log(Tc) between adjacent segments (analogous to the GMRF precision).

`SkylineResult::tc_schedule` holds $T_c(t)$ as a `PiecewiseConstantFn` with the interior segment boundaries as breakpoints; the coalescent prior and the merger rates evaluate it, and each end segment extends its value to all times beyond the span.

v1: [`packages/treetime/src/coalescent/skyline.rs`](../../packages/treetime/src/coalescent/skyline.rs).
v0: [`packages/legacy/treetime/treetime/merger_models.py#L281`](../../packages/legacy/treetime/treetime/merger_models.py#L281).
v1 uses a convex Newton solve in log $T_c$; v0 uses SLSQP via `scipy.optimize.minimize`. See [kb/decisions/coalescent-skyline-convex-log-tc.md](../decisions/coalescent-skyline-convex-log-tc.md).

---

## Relaxed Clock

Relaxed molecular clocks allow the substitution rate to vary across branches, relaxing the strict-clock assumption (<a id="cite-9"></a>[Zuckerkandl and Pauling 1965](https://doi.org/10.1016/B978-1-4832-2734-4.50017-6) [[9](#ref-9)]) of a single uniform rate. Rate variation arises from differing generation times, population sizes, metabolic rates, and selective pressures across lineages.

TreeTime implements an autocorrelated model where descendant branch rates correlate with parent rates, following <a id="cite-10"></a>[Thorne, Kishino, and Painter 1998](https://doi.org/10.1093/oxfordjournals.molbev.a025892) [[10](#ref-10)]. Each branch carries a rate multiplier gamma: `effective_rate = clock_rate * gamma`. This per-branch gamma is unrelated to rate variation across sites, which v1 models with partitions ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md)). The model penalizes deviation from gamma=1 (slack parameter) and rate differences between parent and child (coupling parameter).

When coupling > 0, closely related branches have similar rates (autocorrelated clock, matching the biological expectation that rate-influencing traits evolve gradually). When coupling = 0, the model degenerates to an uncorrelated clock where each branch rate is independent (<a id="cite-11"></a>[Drummond et al. 2006](https://doi.org/10.1371/journal.pbio.0040088) [[11](#ref-11)]). <a id="cite-12"></a>[Lepage et al. 2007](https://doi.org/10.1093/molbev/msm193) [[12](#ref-12)] compared relaxed clock models and found that autocorrelated models perform better when rate variation is driven by lineage-specific traits, while uncorrelated models handle episodic rate changes better.

v1: [`packages/treetime/src/timetree/optimization/relaxed_clock.rs`](../../packages/treetime/src/timetree/optimization/relaxed_clock.rs).
v0: `TreeTime.relaxed_clock()` in [`packages/legacy/treetime/treetime/treetime.py`](../../packages/legacy/treetime/treetime/treetime.py).
CLI: `--relax <SLACK> <COUPLING>`, both values required; without the flag the clock is strict.

### Algorithm

`apply_relaxed_clock()` (`#apply_relaxed_clock`) [packages/treetime/src/timetree/optimization/relaxed_clock.rs#L11-L93](../../packages/treetime/src/timetree/optimization/relaxed_clock.rs#L11-L93) runs two passes:

- Postorder pass ([packages/treetime/src/timetree/optimization/relaxed_clock.rs#L26-L58](../../packages/treetime/src/timetree/optimization/relaxed_clock.rs#L26-L58)): computes quadratic penalty coefficients k1, k2 per node. The penalty function is `stiffness * (gamma * actual_len - optimal_len)^2 + slack * (gamma - 1)^2`, with a coupling term `coupling * (gamma - gamma_child)^2`.
- Preorder pass ([packages/treetime/src/timetree/optimization/relaxed_clock.rs#L60-L86](../../packages/treetime/src/timetree/optimization/relaxed_clock.rs#L60-L86)): computes optimal gamma per branch. Root: `gamma = max(0.1, -0.5 * k1 / k2)`. Non-root: `gamma = max(0.1, (coupling * parent_gamma - 0.5 * k1) / (coupling + k2))`.

`actual_len` and `optimal_len` are both substitutions per site. `optimal_len` is the mutation length of the edge (input or ML). `actual_len` is the duration between the inferred dates of the edge's nodes times the clock rate, from `date_branch_lengths()` [packages/treetime/src/timetree/inference/result.rs](../../packages/treetime/src/timetree/inference/result.rs); an edge without both dates falls back to `optimal_len`. This is v0's contrast of `clock_length` against `mutation_length` ([packages/legacy/treetime/treetime/treetime.py#L1096-L1098](../../packages/legacy/treetime/treetime/treetime.py#L1096-L1098)).

The `one_mutation` parameter (one divided by the total sequence length of all partitions) sets the scale for branch length penalties. Gamma values are clamped to a minimum of 0.1 to prevent degenerate solutions.

### Gamma consumption

`compute_branch_length_distribution()` (`#compute_branch_length_distribution`) uses the argument `branch_rate` (the clock rate times `gamma`, computed by the caller) to convert the branch-length grid to a time grid. `blended_clock_branch_lengths()` (`#blended_clock_branch_lengths`) [packages/treetime/src/timetree/inference/runner.rs](../../packages/treetime/src/timetree/inference/runner.rs) uses `clock_rate * gamma * duration` for the clock branch lengths of the marginal reconstruction.

### References

- Zuckerkandl & Pauling (1962). "Molecular Disease, Evolution, and Genic Heterogeneity." In Kasha & Pullman (eds.), Horizons in Biochemistry, pp. 189-225. Academic Press

---

## Polytomy Resolution

A polytomy (multifurcation) is a node with more than two children, arising from insufficient phylogenetic signal to resolve the true bifurcating topology (soft polytomy) or from genuine simultaneous divergence (hard polytomy, rare). Tree builders (IQ-TREE, FastTree, RAxML) resolve zero-length branches into arbitrary bifurcations. v0 and v1 collapse these back into polytomies before the timetree loop and re-resolve them in a way consistent with the temporal ordering of nodes. Both versions check internal edges shorter than $0.1/L$, where $L$ is the alignment length. v0's `prune_short_branches()` skips gapped pairs when testing sequence agreement at zero length. In v1, `fn collapse_short_internal_edges()` keeps edges with indels ([kb/algo/optimization.md](optimization.md)). It runs after each ML branch-length step of the pre-loop with re-estimated branch lengths, and once on a marginal reconstruction of the input tree before the first reroot with input branch lengths and an alignment. Without an alignment no collapse runs, because no sequences are compared. v1 keeps a node with a date constraint, which v0 removes ([kb/v0-errata/timetree-short-branch-pruning-drops-dated-internal-node.md](../v0-errata/timetree-short-branch-pruning-drops-dated-internal-node.md)), and adds the removed length to the child edges, which v0 drops ([kb/decisions/timetree-short-branch-collapse-keeps-the-collapsed-length.md](../decisions/timetree-short-branch-collapse-keeps-the-collapsed-length.md)). The collapse lowers the coverage of the date intervals: [kb/issues/M-timetree-short-branch-collapse-lowers-date-interval-coverage.md](../issues/M-timetree-short-branch-collapse-lowers-date-interval-coverage.md).

v1 uses mutation-conditioned stochastic coalescent sampling. v0 provides stochastic and greedy generators, but v1 corrects three documented v0 defects in the stochastic rate selection, parent bound, and arrival handling.

v1: [`packages/treetime/src/timetree/optimization/polytomy/`](../../packages/treetime/src/timetree/optimization/polytomy/).
v0: `generate_subtree()` in [`packages/legacy/treetime/treetime/treetime.py`](../../packages/legacy/treetime/treetime/treetime.py).

For live lineages, let $M$ be the remaining substitution count and let $R$ be the mutation-free lineages. The competing event rates are

$$R_{\mathrm{mut}}=\mu M, \qquad R_{\mathrm{coal}}=\max(0, |R|-1)\kappa(t),$$

where $\mu$ is the whole-alignment mutation rate and $\kappa(t)=\max(1/2,\bar k(t)-1)/(2T_c(t))$ is the per-branch merger-rate schedule of the frozen expected lineage counts (`LineageExpectation::merger_rate_schedule`). One unit-exponential hazard threshold is integrated across lineage arrivals, merger-rate breakpoints, and the parent bound. A mutation event selects a lineage in exact proportion to its integer remaining count. A coalescent event selects two mutation-free lineages uniformly.

- `simulate_subtree()` in [packages/treetime/src/timetree/optimization/polytomy/sweep.rs](../../packages/treetime/src/timetree/optimization/polytomy/sweep.rs) performs pure seeded simulation and returns a validated merger plan. It rejects non-finite times and rates, rejects rate overflow, and leaves residual polytomies when the parent bound stops the sweep.
- `apply_plan()` in [packages/treetime/src/timetree/optimization/polytomy/apply.rs](../../packages/treetime/src/timetree/optimization/polytomy/apply.rs) validates the complete plan before graph mutation, then creates internal nodes and reparents children.
- `resolve_polytomies()` in [packages/treetime/src/timetree/optimization/polytomy/resolve.rs](../../packages/treetime/src/timetree/optimization/polytomy/resolve.rs) collects exact reconstructed substitution counts when available, applies the plan, removes obsolete single-child nodes, and rebuilds the graph.
- `resolve_polytomies()` returns the times of the nodes it creates. `require_internal_node_times()` checks that every internal node has a finite time, before the first graph mutation and again for the resolved tree.

After resolution, partition data is reconciled with the new topology before inference resumes. The same seed and input state produce the same sampled plan. See [kb/decisions/timetree-stochastic-polytomy-resolution.md](../decisions/timetree-stochastic-polytomy-resolution.md) and the three `timetree-stochastic-resolve-*` entries in [kb/v0-errata/](../v0-errata/).

---

## Clock Filter / Outlier Detection

IQD-based outlier detection that marks leaves with anomalous root-to-tip divergence as bad branches.

v1: the IQD filter in [`packages/treetime/src/clock/clock_filter.rs`](../../packages/treetime/src/clock/clock_filter.rs), the timetree outlier report in [`packages/treetime/src/timetree/optimization/outliers.rs`](../../packages/treetime/src/timetree/optimization/outliers.rs), the leaf flags in [`packages/treetime/src/timetree/inference/bad_branches.rs`](../../packages/treetime/src/timetree/inference/bad_branches.rs).

- `report_outliers()` (`#report_outliers`) [packages/treetime/src/timetree/optimization/outliers.rs](../../packages/treetime/src/timetree/optimization/outliers.rs): lists the outliers in the log, with the given date, the date that the clock implies, and the residual
- `bad_leaves()` (`#bad_leaves`) [packages/treetime/src/timetree/inference/bad_branches.rs](../../packages/treetime/src/timetree/inference/bad_branches.rs): flags the leaves without a date and the outlier leaves
- `derive_bad_branches()` (`#derive_bad_branches`) [packages/treetime/src/timetree/inference/bad_branches.rs](../../packages/treetime/src/timetree/inference/bad_branches.rs): derives the flags of the current tree at the start of every time inference. A node with its own date is never bad; any other internal node is bad when all its children are bad. See [kb/decisions/timetree-dated-internal-node-never-bad-branch.md](../decisions/timetree-dated-internal-node-never-bad-branch.md)

---

## Convergence Monitoring

Tracks optimization loop convergence via sequence change counts and likelihood components. TreeTime-specific metrics.

v1: [`packages/treetime/src/timetree/convergence/`](../../packages/treetime/src/timetree/convergence/).

- `struct TimetreeOptimizer` [packages/treetime/src/timetree/convergence/optimizer.rs#L12-L106](../../packages/treetime/src/timetree/convergence/optimizer.rs#L12-L106): iteration controller that records `ConvergenceMetrics` per round and stops when converged or max iterations reached. Each record also goes to an optional `TraceSink` (the CSV tracelog)
- `fn ConvergenceMetrics::has_converged` [packages/treetime/src/timetree/convergence/metrics.rs#L26-L31](../../packages/treetime/src/timetree/convergence/metrics.rs#L26-L31): a round converges when no polytomy was resolved (`n_resolved == 0`) and the node times settled: the largest node-time change is below `NODE_TIME_TOLERANCE_YEARS`, or `n_diff == 0` when no node time is available
- `count_sequence_changes()` (`#count_sequence_changes`) [packages/treetime/src/timetree/convergence/sequence_changes.rs#L9-L13](../../packages/treetime/src/timetree/convergence/sequence_changes.rs#L9-L13): compares ancestral state snapshots position-by-position across all internal nodes and partitions
- `capture_ancestral_states()` (`#capture_ancestral_states`) [packages/treetime/src/timetree/convergence/sequence_changes.rs#L15-L26](../../packages/treetime/src/timetree/convergence/sequence_changes.rs#L15-L26): snapshots reconstructed sequences for all internal nodes. Captured before polytomy resolution to avoid inflating n_diff with newly created nodes.

### Log-likelihood components

Components use `LogLh`, while distribution grids and probability arrays remain native `f64`. The fields of `ConvergenceMetrics` hold them: `log_lh_seq`, `log_lh_time` and `log_lh_coal`.

- `compute_sequence_log_lh()` (`#compute_sequence_log_lh`) [packages/treetime/src/timetree/convergence/likelihood.rs#L6-L17](../../packages/treetime/src/timetree/convergence/likelihood.rs#L6-L17): sum of per-partition root log-likelihoods from marginal reconstruction
- `log_lh_time`: `log_marginal_likelihood()` (`#log_marginal_likelihood`) [packages/treetime/src/timetree/inference/result.rs#L16-L28](../../packages/treetime/src/timetree/inference/result.rs#L16-L28), stored in `TimeInference` by `fn infer_times` [packages/treetime/src/timetree/inference/runner.rs#L158-L164](../../packages/treetime/src/timetree/inference/runner.rs#L158-L164): log mass of the root's subtree distribution, whose amplitude carries the levels of all messages and factors (see [distribution-tails-and-arithmetic.md](../decisions/distribution-tails-and-arithmetic.md#amplitude-re-peaking-and-normalization)). Branch-length likelihoods enter normalized to their peaks, so the value is the log marginal likelihood relative to each branch's sequence optimum, coalescent prior included. Under a coalescent prior it adds the normalization $P+R$ of the mean-field prior (`CoalescentPrior::log_normalization`), so values from runs whose lineage counts were frozen at different rates are comparable; see [coalescent.md](coalescent.md#normalization).
- `log_lh_coal`: `CoalescentTimescale::expected_log_likelihood()` (`#expected_log_likelihood`) [packages/treetime/src/timetree/coalescent_timescale.rs#L143-L156](../../packages/treetime/src/timetree/coalescent_timescale.rs#L143-L156): expected complete-data coalescent log-likelihood $-\sum_i I_i/T_{c,i}-\sum_i M_i\ln T_{c,i}$ of the round's posteriors under the round's $T_c$, the objective the $T_c$ fit maximizes

---

## Iterative EM-like Refinement

Alternates sequence reconstruction (E-step) and time inference (M-step), iterating until convergence ([[3](#ref-3)], Section 2.4). Each iteration optionally applies relaxed clock rate estimation, resolves polytomies, and re-estimates the clock model.

A single backward and forward pass over per-branch length likelihoods already gives a timetree. Iteration is needed only for the optional parts. Some form a cycle: node times determine the coalescent likelihood, and the coalescent prior changes the node times. Others alternate in EM style: branch times are optimized for a fixed coalescent model or fixed rate multipliers, then those are optimized for fixed times. v1 runs the loop up to `--max-iter` times even when no optional part is enabled.

v1: [`packages/treetime/src/timetree/round.rs`](../../packages/treetime/src/timetree/round.rs), driven by [`packages/treetime/src/timetree/refinement_loop.rs`](../../packages/treetime/src/timetree/refinement_loop.rs).

- `refinement_round()` (`#refinement_round`) [packages/treetime/src/timetree/round.rs](../../packages/treetime/src/timetree/round.rs): takes one round state by value and names each state transition: relaxed-clock update (`relax_clock`), topology refinement (`refine_topology`), inference rebuild (`refresh_times`), ancestral-state comparison, and clock re-estimation (`update_clock_model`; with a coalescent prior the rate steps toward the maximum of `log_lh_time`, see [timetree-clock-rate-by-marginal-likelihood.md](../decisions/timetree-clock-rate-by-marginal-likelihood.md)). `TopologyOutcome` distinguishes an unchanged tree from a changed tree with a resolved-node count, so callers handle topology status explicitly. A changed topology triggers partition reconciliation in `fn refine_topology` [packages/treetime/src/timetree/round.rs#L127-L202](../../packages/treetime/src/timetree/round.rs#L127-L202); the relaxed-clock rate multipliers keep their values, a merged edge takes that of its child edge, and a new edge gets 1 (`fn reconcile_gammas()`). `fn refresh_times` [packages/treetime/src/timetree/round.rs#L222-L245](../../packages/treetime/src/timetree/round.rs#L222-L245) then runs the marginal reconstruction, the model update of `fn update_partition_models()` [packages/treetime/src/optimize/partition_models.rs](../../packages/treetime/src/optimize/partition_models.rs), which fits W and π of the `infer` partitions and the partition rates again on the clock branch lengths of the round ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)), and the time inference with the active coalescent prior. The round returns the latest `TimeInference` and rate multipliers as values.

---

## Confidence Intervals

Node date uncertainty has two independent sources ([[3](#ref-3)], Section 2.2):

1. Mutation stochasticity. The Poisson process of substitution accumulation creates branch length uncertainty, which propagates through the backward/forward belief propagation passes. The marginal posterior distribution at each node captures this. Nodes constrained by many descendant dates have narrow posteriors; weakly constrained nodes have wide posteriors.
2. Clock rate uncertainty. The rate standard deviation is `--clock-std-dev` when given, otherwise, for an estimated rate with a known sequence length, the one of the Gaussian timetree at the final rate (`fn GaussianTree::clock()`, [`packages/treetime/src/clock/gaussian.rs`](../../packages/treetime/src/clock/gaussian.rs); [kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md)). v0 takes it from the covariance of the `--covariation` regression. All node times scale inversely with the rate, so rate uncertainty propagates to all dates. Nodes near the root have the highest sensitivity: a 10% rate error shifts the root date by 10% of the tree depth.

v1: [`packages/treetime/src/timetree/confidence.rs`](../../packages/treetime/src/timetree/confidence.rs), [`packages/treetime/src/timetree/max_posterior_region.rs`](../../packages/treetime/src/timetree/max_posterior_region.rs).
v0: `get_max_posterior_region()` (`#get_max_posterior_region`), `calc_rate_susceptibility()` (`#calc_rate_susceptibility`), `date_uncertainty_due_to_rate()` (`#date_uncertainty_due_to_rate`), `combine_confidence()` (`#combine_confidence`) in [`packages/legacy/treetime/treetime/clock_tree.py#L1010-L1230`](../../packages/legacy/treetime/treetime/clock_tree.py#L1010-L1230).

Both v0 and v1 use 90% confidence regions throughout: `CI_FRACTION=0.9` in v1, `fraction=0.9` in v0's `get_max_posterior_region`. The derived quantile bounds are `(0.05, 0.95)` (5% in each tail). The two sources use different statistical operations to produce "90% CI":

- Mutation: 90% HPD (highest posterior density) - the shortest interval containing 90% of the probability mass. Tighter than equal-tailed CI for skewed distributions.
- Rate: 90% equal-tailed interval via probit scaling - maps ±1 sigma rate sensitivity dates to the 5th/95th percentile using standard normal z-scores (z=±1.645).
- Combined: quadrature sum of deviations - a Gaussian-approximation heuristic, not a formal CI of the joint distribution.

### Orchestrator

`extract_confidence_intervals()` (`#extract_confidence_intervals`) computes per-node CI:

1. Mutation contribution from the maximum posterior region that the forward pass stored for the node. The forward step computes it with `max_posterior_region()` (`#max_posterior_region`) on the marginal time posterior, only when the inference requests regions; `extract_confidence_intervals()` returns an internal error for an inference without regions
2. Rate contribution from `date_uncertainty_due_to_rate()` on rate susceptibility triples, with the quantile pair that matches the peak location: `(0.05, 0.95)` for an interior peak, `(0, 0.9)` for a peak at the latest date, `(0.1, 1)` for a peak at the earliest date, as v0 passes them through `get_confidence_interval`
3. Combination via `confidence_bounds()` and `combine_in_quadrature()`: quadrature sum, clipped to the hard sides of the subtree distribution
4. Delta distributions yield `[date, date]`; nodes without a distribution and without rate dates yield the identity interval `[date, date]`

### Mutation contribution: HPD region

v0: `get_max_posterior_region(node, fraction=0.9)` (`clock_tree.py:1146-1230`) finds the narrowest interval containing `fraction` of the probability mass, using `scipy.optimize.minimize_scalar` (Brent) for the threshold search.

v1: `max_posterior_region()` (`#max_posterior_region`) integrates the posterior with the mass model of `struct MassProfile`: the trapezoid rule of the grid samples in regular cells, as v0 does on its grid, a power law in cells next to a zero-density point, and the tail laws beyond the grid in closed form ([kb/decisions/timetree-posterior-statistics-count-tail-mass.md](../decisions/timetree-posterior-statistics-count-tail-mass.md)). The peak is the grid minimum of $y$; a tie resolves to the latest date, which is v0's first minimum on its time-before-present axis.

- Peak inside the grid: the region is bounded by the crossings of a level $h$ above the peak on each side, and $h$ is chosen so that the region holds 90% of the mass. v1 solves for $h$ with Brent's method inside one continuous level interval, and checks that the region holds 90% of the mass, where v0 runs a Brent minimizer on $(0.9 - \text{mass}(h))^2$. On a shallow posterior that minimizer stops on a plateau and v0 reports the whole support ([kb/v0-errata/timetree-max-posterior-region-brent-plateau.md](../v0-errata/timetree-max-posterior-region-brent-plateau.md)). On a side that is not monotone, v1 uses the first crossing outward from the peak ([kb/v0-errata/timetree-max-posterior-region-multimodal-side.md](../v0-errata/timetree-max-posterior-region-multimodal-side.md))
- Peak at the latest date: `[Q(0.1), t_max]`; peak at the earliest date: `[t_min, Q(0.9)]`, where `Q` is the inverse CDF. v0 reaches these through `get_confidence_interval(node, (0, 0.9))` and `(0.1, 1)` on its reversed axis
- Point distribution: `[t, t]`

The interval is clipped only at the hard sides of the node's subtree distribution, not at the grid ends of the posterior ([kb/decisions/timetree-forward-posterior-trimming.md](../decisions/timetree-forward-posterior-trimming.md#confidence-intervals-are-clipped-at-physical-bounds)).

### Rate contribution: susceptibility analysis

`compute_rate_susceptibility()` (`#compute_rate_susceptibility`) scales per-edge gamma values at `rate ± rate_std`, runs timetree inference three times, stores per-node date triples `[lower_date, central_date, upper_date]` sorted by date value.

v0: `calc_rate_susceptibility()` (`#calc_rate_susceptibility`) in [`clock_tree.py#L1010-L1066`](../../packages/legacy/treetime/treetime/clock_tree.py#L1010-L1066). Same gamma scaling approach: `gamma_new = gamma_orig * new_rate / current_rate`.

`date_uncertainty_due_to_rate()` (`#date_uncertainty_due_to_rate`) converts the date triple to CI bounds via the probit function (inverse normal CDF):

```
z_lower = probit(0.05) = -1.645
z_upper = probit(0.95) = +1.645
ci_lower = central + z_lower * |lower - central|
ci_upper = central + z_upper * |upper - central|
```

This is a split-normal (two-piece normal) approximation: lower and upper deviations are scaled independently as one-sided standard deviations. The standard normal probit is used for both sides. This matches v0 (`clock_tree.py:1083-1085`) and is valid when `rate_std << rate` (the rate-to-date mapping is approximately linear and the rate estimate is approximately Gaussian from regression CLT). For extreme asymmetry (rate_std approaching rate, triggering the `0.1 * rate` floor on the lower rate), the approximation is biased because the proper split-normal quantile function includes a normalization factor `A = sqrt(2/pi) / (sigma_l + sigma_u)` that the probit mapping omits.

The default interval of the v0 function holds a typo that its own callers never reach: [kb/v0-errata/confidence-interval-default-typo.md](../v0-errata/confidence-interval-default-typo.md).

### Combination

`combine_in_quadrature()` (`#combine_in_quadrature`) combines independent CI contributions via quadrature sum, treating the two deviations as independent Gaussian-like errors:

```
lower = center - sqrt((rate_lo - center)^2 + (mutation_lo - center)^2)
upper = center + sqrt((rate_hi - center)^2 + (mutation_hi - center)^2)
```

Clipped to distribution domain (physical limits). This is a first-order Gaussian approximation ([[3](#ref-3)], Section 2.2). The combined interval is wider than either source alone but narrower than the sum of deviations.

v0: `combine_confidence()` (`clock_tree.py:1090-1101`). Same formula.

---

## Timetree Runner

Single timetree inference pass: branch distributions, backward pass, forward pass. This is the inner loop called by the estimation pipeline and by rate susceptibility analysis.

v1: [`packages/treetime/src/timetree/inference/runner.rs`](../../packages/treetime/src/timetree/inference/runner.rs).

- `fn infer_times` [packages/treetime/src/timetree/inference/runner.rs#L78-L165](../../packages/treetime/src/timetree/inference/runner.rs#L78-L165): computes branch distributions, then performs backward and forward propagation under the optional coalescent prior that the caller passes in.

---

## Estimation Pipeline

End-to-end timetree estimation from input to output.

v1: [`packages/treetime/src/timetree/pipeline.rs`](../../packages/treetime/src/timetree/pipeline.rs), called by the CLI command in [`packages/app-commands/src/commands/timetree/run.rs`](../../packages/app-commands/src/commands/timetree/run.rs).

- `fn run_timetree_estimation` [packages/app-commands/src/commands/timetree/run.rs#L52](../../packages/app-commands/src/commands/timetree/run.rs#L52): loads the input data, builds `TimetreeParams` from the CLI arguments, runs the pipeline and writes the outputs
- `fn run` [packages/treetime/src/timetree/pipeline.rs#L62-L159](../../packages/treetime/src/timetree/pipeline.rs#L62-L159): estimates the initial clock model, initializes the branch model, runs the pre-loop steps (ML branch-length optimization, short-branch collapse, rerooting, clock filter), runs the init phase, iterates refinement rounds with convergence monitoring, computes the final times and confidence data, runs the last marginal reconstruction on the clock lengths of the final dates (`fn refine_final_times()`, [kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](../decisions/timetree-final-reconstruction-on-the-written-dates.md)), and gathers the results. The model document of the run holds the models of the last round and the final clock rate ([kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md))
- `fn initialize` [packages/treetime/src/timetree/init.rs#L28](../../packages/treetime/src/timetree/init.rs#L28): seeds the expected lineage counts from the Gaussian node-time marginals at the regression rate, fits the coalescent time scale to them, runs one time inference under that prior (without a prior when the configuration requests none, or first without one when the Gaussian timetree is not available) and rebuilds the expected lineage counts from its posteriors

---

## Reroot

Clock-based rerooting with partition state update. Searches for the root position that maximizes temporal signal (positive clock rate, minimal regression residuals).

v1: [`packages/treetime/src/timetree/optimization/reroot.rs`](../../packages/treetime/src/timetree/optimization/reroot.rs).

- `reroot_tree()` (`#reroot_tree`) [packages/treetime/src/timetree/optimization/reroot.rs#L24-L72](../../packages/treetime/src/timetree/optimization/reroot.rs#L24-L72): performs clock regression with rerooting, applies topology changes to partitions (edge split, edge merge, inverted edges), recomputes marginal messages

---

## References

- <a id="ref-1"></a>Pearl, Judea. 1988. _Probabilistic Reasoning in Intelligent Systems: Networks of Plausible Inference._ Morgan Kaufmann. ISBN 978-0-934613-73-2. https://doi.org/10.1016/C2009-0-27609-4 [↩](#cite-1)
- <a id="ref-2"></a>Kingman, J. F. C. 1982. "The Coalescent." _Stochastic Processes and their Applications_ 13(3):235-248. https://doi.org/10.1016/0304-4149(82)90011-4 [↩](#cite-2)
- <a id="ref-3"></a>Sagulenko, Pavel, Vadim Puller, and Richard A. Neher. 2018. "TreeTime: Maximum-Likelihood Phylodynamic Analysis." _Virus Evolution_ 4(1):vex042. https://doi.org/10.1093/ve/vex042 [↩](#cite-3)
- <a id="ref-4"></a>Brent, Richard P. 1973. _Algorithms for Minimization Without Derivatives._ Prentice-Hall. ISBN 0-13-022335-2. https://maths-people.anu.edu.au/brent/pub/pub011.html [↩](#cite-4)
- <a id="ref-5"></a>Pybus, Oliver G., Andrew Rambaut, and Paul H. Harvey. 2000. "An Integrated Framework for the Inference of Viral Population History from Reconstructed Genealogies." _Genetics_ 155(3):1429-1437. https://doi.org/10.1093/genetics/155.3.1429 [↩](#cite-5)
- <a id="ref-6"></a>Drummond, Alexei J., Andrew Rambaut, Beth Shapiro, and Oliver G. Pybus. 2005. "Bayesian Coalescent Inference of Past Population Dynamics from Molecular Sequences." _Molecular Biology and Evolution_ 22(5):1185-1192. https://doi.org/10.1093/molbev/msi103 [↩](#cite-6)
- <a id="ref-7"></a>Minin, Vladimir N., Erik W. Bloomquist, and Marc A. Suchard. 2008. "Smooth Skyride Through a Rough Skyline: Bayesian Coalescent-Based Inference of Population Dynamics." _Molecular Biology and Evolution_ 25(7):1459-1471. https://doi.org/10.1093/molbev/msn090 [↩](#cite-7)
- <a id="ref-8"></a>Strimmer, Korbinian, and Oliver G. Pybus. 2001. "Exploring the Demographic History of DNA Sequences Using the Generalized Skyline Plot." _Molecular Biology and Evolution_ 18(12):2298-2305. https://doi.org/10.1093/oxfordjournals.molbev.a003776
- <a id="ref-9"></a>Zuckerkandl, Emile, and Linus Pauling. 1965. "Evolutionary Divergence and Convergence in Proteins." In _Evolving Genes and Proteins,_ edited by Vernon Bryson and Henry J. Vogel, 97-166. Academic Press. https://doi.org/10.1016/B978-1-4832-2734-4.50017-6 [↩](#cite-9)
- <a id="ref-10"></a>Thorne, Jeffrey L., Hirohisa Kishino, and Ian S. Painter. 1998. "Estimating the Rate of Evolution of the Rate of Molecular Evolution." _Molecular Biology and Evolution_ 15(12):1647-1657. https://doi.org/10.1093/oxfordjournals.molbev.a025892 [↩](#cite-10)
- <a id="ref-11"></a>Drummond, Alexei J., Simon Y. W. Ho, Matthew J. Phillips, and Andrew Rambaut. 2006. "Relaxed Phylogenetics and Dating with Confidence." _PLoS Biology_ 4(5):e88. https://doi.org/10.1371/journal.pbio.0040088 [↩](#cite-11)
- <a id="ref-12"></a>Lepage, Thomas, David Bryant, Herve Philippe, and Nicolas Lartillot. 2007. "A General Comparison of Relaxed Molecular Clock Models." _Molecular Biology and Evolution_ 24(12):2669-2680. https://doi.org/10.1093/molbev/msm193 [↩](#cite-12)
- <a id="ref-13"></a>Felsenstein, Joseph. 1985. "Confidence Limits on Phylogenies: An Approach Using the Bootstrap." _Evolution_ 39(4):783-791. https://doi.org/10.2307/2408678
- <a id="ref-14"></a>Koller, Daphne, and Nir Friedman. 2009. _Probabilistic Graphical Models: Principles and Techniques._ MIT Press. ISBN 978-0-262-01319-2. https://mitpress.mit.edu/9780262013192/probabilistic-graphical-models/ [↩](#cite-14)

---

## File Index

| File                                                                                                 | Algorithms                                                            |
| ---------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------- |
| [`packages/treetime/src/timetree/inference/`](../../packages/treetime/src/timetree/inference/)       | Belief propagation, branch distributions, timetree runner             |
| [`packages/treetime/src/coalescent/`](../../packages/treetime/src/coalescent/)                       | Kingman coalescent, skyline, Tc optimization                          |
| [`packages/treetime/src/timetree/optimization/`](../../packages/treetime/src/timetree/optimization/) | Polytomy, relaxed clock, reroot, outlier report, marginal clock rate  |
| [`packages/treetime/src/timetree/convergence/`](../../packages/treetime/src/timetree/convergence/)   | Convergence monitoring, likelihood tracking, sequence change counting |
| [`packages/app-output/src/`](../../packages/app-output/src/)                                         | Output writers: tree outputs, confidence intervals, coalescent, RTT   |
| [`packages/treetime/src/timetree/round.rs`](../../packages/treetime/src/timetree/round.rs)           | EM-like iterative refinement                                          |
| [`packages/treetime/src/timetree/pipeline.rs`](../../packages/treetime/src/timetree/pipeline.rs)     | End-to-end estimation pipeline                                        |
| [`packages/treetime/src/timetree/segments.rs`](../../packages/treetime/src/timetree/segments.rs)     | Pipeline on graphs of segment trees                                   |
