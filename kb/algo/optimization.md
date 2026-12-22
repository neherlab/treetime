# Numerical Optimization Algorithms

## Newton-Raphson for Branch Length Optimization

Per-edge branch length optimization using Newton's method with analytical first and second derivatives of the log-likelihood, in sqrt(t) space (`solve_newton`): chain rule with $s = \sqrt{t}$, update $s_{\text{new}} = s - \operatorname{clamp}(\ell'_s/\ell''_s,\ s - \sqrt{s^2 + 1},\ s)$. The lower step bound limits one step to a $t$ increase of 1. The parameterization reduces the Poisson indel Hessian singularity from $O(1/t^2)$ in $t$ space to $O(1/t)$.

The search keeps a bracket $[s_{lo}, s_{hi}]$ in $s$-space that the sign of the slope narrows after each evaluation. A Newton step is taken when the curvature is negative and the step stays inside the bracket; otherwise the iteration bisects the bracket away from the current point. The iteration reports convergence at a concave maximum within tolerance, at a point with zero slope and curvature and no better sampled neighbor, or when the bracket is within tolerance, provided the current point is the best so far. A positive slope at the upper search bound gives `SearchBound` when the best point is within tolerance of that bound. After 50 iterations it returns the best point with the status iteration limit, which raises the `branch-lengths-not-converged` run warning.

Newton's method converges only from a start inside its basin of attraction. Input branch lengths usually satisfy this. `--initial-branch-lengths=auto` replaces missing or invalid lengths and zero lengths where the indel term requires a positive length. `never` rejects these cases and `always` replaces all lengths. The estimates start from the observed substitution count divided by the edge's effective (non-gap) length, or from the indel count over the indel rate on an edge with indels only. If that rate is zero, the fallback is one mutation. With zero effective length the guess is one mutation for an edge with indels and 0.1 mutations otherwise. v1: `fn guess_initial_branch_lengths()` in [`packages/treetime/src/optimize/dispatch.rs#L210-L256`](../../packages/treetime/src/optimize/dispatch.rs#L210-L256).

v1: [`packages/treetime/src/optimize/method_newton.rs`](../../packages/treetime/src/optimize/method_newton.rs).

v0 uses Brent's method (`scipy.optimize.minimize_scalar`) in $\sqrt{t}$ space with a Hamming-distance bracket. v1 ships two methods (Brent and Newton in $\sqrt{t}$ coordinates) selectable via `--optimizer`; `brent` is the default. It uses the same square-root parameterization and corresponding substitution-likelihood objective form as v0, but the solver, bounds, tolerances, regularization, indel term, and resulting branch lengths are not exactly equivalent. The Newton method computes analytical derivatives from cached eigenvalue-space coefficients. The implementation evaluates the second derivative in a centered eigenvalue form to reduce cancellation relative to subtracting two independently accumulated moments; its signed weights are not a posterior distribution or Welford recurrence. See [feature inventory](../features/optimize.md) for parity evidence and [intentional change](../decisions/optimize-newton-raphson-per-edge.md) for the per-method rationale.

The method is described in <a id="cite-1"></a>[Nocedal and Wright 2006](https://doi.org/10.1007/978-0-387-40065-5) [[1](#ref-1)], Chapter 2, and <a id="cite-2"></a>[Felsenstein 2003](https://www.oup.com.au/books/higher-education/biology/9780878931774) [[2](#ref-2)], Chapter 16.

---

## Branch Lengths on Graphs of Segment Trees

On a graph of segment trees ([kb/proposals/edge-scoped-inheritance.md](../proposals/edge-scoped-inheritance.md)) each partition follows its segment's `Inheritance`, and the objective of an edge sums the contributions of the partitions that carry it (`EdgeContributions::with_edge()`). An edge shared by several segments therefore gets one length fitted to all of them, while an edge of one segment is fitted to that segment alone. Per-partition rates, when estimated, express the speed of each segment relative to the others. The initial guess counts substitutions and effective lengths only over the carrying partitions. Indel rates are estimated per alignment over the edges of its segment, and the Poisson term of an edge uses the summed rates of the segments it carries.

Tests: when every segment carries every edge, the result is bit-identical to the multi-partition optimization of the same tree; when no edge is shared, each segment's lengths equal a separate optimization of its tree (within the solver thresholds, which depend on the total sequence length). On the toy reassortment graph (one simulation, JC69), the mean absolute error against the true lengths falls from 0.0077 to 0.0039 on edges of two segments and from 0.0064 to 0.0047 on edges of three segments, and stays at 0.0037 on edges of one segment.

The loop optimizes all edges of a tree at once from one set of messages. On a segment graph, a segment sees two edges only through their sum where it passes through a node (one carrying parent edge and one carrying child edge) and at its own root (two carrying child edges); optimized together, both edges correct the same deficit and overshoot. `series_groups()` colors such pairs into different groups, which are optimized one after another with a marginal update between them. At a node through which every segment passes (a reassortment node with one child edge, or a merge of lineages with disjoint segments with one parent edge), the node's time is not identifiable: before the loop, the length of the single edge on one side moves to the edges on the other side, which keeps the sums of every segment, and that edge is held at zero (`move_timeless_lengths()`). Trees form one group and have no such nodes.

> [!IMPORTANT]
> **Investigation required.** Check the reported errors on the toy graph and the simulated segment trees with the current optimizer. On branches shared by four segments, the reported root mean square error against expected substitutions was 0.7 to 0.8 substitutions for joint fits and 1.2 to 1.5 for separate fits.

Topology edits and rerooting are off on such a graph. Series chains of edges through a node with one parent and one child keep their length ratios as on a tree, also when the two edges carry different segments; the indel term of a chain uses the rate of its first edge.

v1: [`packages/treetime/src/optimize/gather.rs`](../../packages/treetime/src/optimize/gather.rs), [`packages/treetime/src/optimize/indel.rs`](../../packages/treetime/src/optimize/indel.rs), [`packages/treetime/src/optimize/pipeline.rs`](../../packages/treetime/src/optimize/pipeline.rs).

---

## Brent's Method for Branch Length Optimization

Per-edge branch length optimization using Brent's derivative-free method (<a id="cite-3"></a>[Brent 1973](https://maths-people.anu.edu.au/brent/pub/pub011.html) [[3](#ref-3)]) via `argmin::BrentOpt`, in sqrt(t) space (`solve_brent`): bracket $[\sqrt{\max(\text{min\_bl},10^{-12})}, \sqrt{\text{upper}}]$, cost function evaluates $-\ell(s^2)$. This is the default and uses v0's parameterization. Tolerance $\epsilon_s$ in $s$-space maps locally to $t$-space precision $\approx 2s^* \epsilon_s$.

v1: [`packages/treetime/src/optimize/method_brent.rs`](../../packages/treetime/src/optimize/method_brent.rs).

v0: `optimal_t_compressed()` at [`packages/legacy/treetime/treetime/gtr.py#L816-L920`](../../packages/legacy/treetime/treetime/gtr.py#L816-L920). Uses `scipy.optimize.minimize_scalar(method='brent')` in sqrt(t) space with bracket `[-sqrt(MAX_BRANCH_LENGTH), sqrt(hamming_distance), sqrt(MAX_BRANCH_LENGTH)]`.

Distinct from existing Brent entries for clock root optimization and coalescent Tc optimization. Those are different optimization targets using the same `BrentOpt` solver.

See also <a id="cite-4"></a>[Press et al. 2007](https://doi.org/10.1017/CBO9780511811340) [[4](#ref-4)], Section 10.3.

---

## Eigendecomposition-Based Likelihood

Precomputes eigenvector coefficients for each edge, enabling efficient per-branch log-likelihood and derivative evaluation without repeated matrix exponential computation. For an eigendecomposition

$$Q=V\operatorname{diag}(\lambda)V^{-1},$$

the transition matrix is

$$P(t)=V\operatorname{diag}(e^{\mu\lambda_c t})V^{-1}.$$

$Q$ here is the normalized rate matrix of the GTR, and $\mu$ is its overall rate. The objective evaluates the exponent $\mu\lambda_c t$ with the eigenvalues of $\mu Q$ (`GTR::rate_eigvals()`), the same transition matrix that the marginal passes use, so a change of one branch length changes the objective and the tree log likelihood by the same amount. Profile-eigenvector products such as `msg.dot(V)` and `msg.dot(V_inv.T)` are independent of branch length and can be cached once per edge.

v1 dense: [`packages/treetime/src/optimize/dense_eval.rs`](../../packages/treetime/src/optimize/dense_eval.rs).
v1 sparse: [`packages/treetime/src/optimize/sparse_eval.rs`](../../packages/treetime/src/optimize/sparse_eval.rs).

[Dense evaluation](../../packages/treetime/src/partition/optimize/dense.rs) keeps coefficient rows in alignment order and iterates over the blocks between excluded ranges. A fully excluded edge skips both matrix products. Sparse evaluation handles variable positions individually and aggregates conserved positions by fixed-state counts. Each representation uses the same site iterator for likelihoods, derivatives and the zero-length check.

If every partition on an edge has zero substitution sites and the indel count and rate are both zero, [dispatch](../../packages/treetime/src/optimize/dispatch.rs) keeps the input length. The objective is constant for every length. This covers entirely missing and entirely inserted sequences under `--no-indels`. With a positive indel rate, even a count of zero contributes a length-dependent term.

The eigendecomposition approach follows <a id="cite-5"></a>[Felsenstein 1981](https://doi.org/10.1007/BF01734359) [[5](#ref-5)] and <a id="cite-6"></a>[Yang 2006](https://doi.org/10.1093/acprof:oso/9780198567028.001.0001) [[6](#ref-6)], Chapter 4.

---

## Poisson Indel Contribution

See [indel-models.md](indel-models.md#poisson-indel-contribution) for the count, rates, likelihood and derivatives. The regraft phase uses only the sequence likelihood. The final phase applies the selected indel policy (`LoopState::objective_indels()` in [`packages/treetime/src/optimize/run_loop.rs`](../../packages/treetime/src/optimize/run_loop.rs)).

---

## Piecewise Linear Interpolation (Uniform Grid)

O(1) interval lookup via `floor((x - x_min) / dx)` for uniformly spaced grids. Used throughout the distribution system for evaluating discretized probability distributions and branch length likelihoods on fixed grids.

v1: `fn Grid.find_interval_index()` [`packages/treetime-grid/src/grid.rs#L218-L228`](../../packages/treetime-grid/src/grid.rs#L218-L228) finds the interval, and `fn GridFn.interp_with_extrap()` [`packages/treetime-grid/src/grid_fn.rs#L121`](../../packages/treetime-grid/src/grid_fn.rs#L121) interpolates in it.

Standard treatment in <a id="cite-7"></a>[Burden and Faires 2010](https://doi.org/10.1007/978-3-319-07671-3) [[7](#ref-7)], Chapter 3.

---

## Exponential Damping for Outer-Loop Convergence

Blends optimized branch lengths with previous values using iteration-dependent weights: `bl = bl_new * (1 - d_i) + bl_old * d_i`, with the floor for nonzero damping described below. Early iterations take conservative steps; later iterations approach the full update. This is intended to moderate oscillation in the alternating marginal-reconstruction and branch-length-update cycle.

v1: `fn apply_damping()` in [`packages/treetime/src/optimize/iteration.rs#L6`](../../packages/treetime/src/optimize/iteration.rs#L6).

v0: `optimize_tree_marginal()` at [`packages/legacy/treetime/treetime/treeanc.py#L1297-L1360`](../../packages/legacy/treetime/treetime/treeanc.py#L1297-L1360) with `damping=0.75` default.

Based on <a id="cite-8"></a>[Sagulenko, Puller, and Neher 2018](https://doi.org/10.1093/ve/vex042) [[8](#ref-8)].

---

## Three-Condition Convergence Check

The optimize outer loop uses three stopping conditions in `run_optimize_loop()` ([`packages/treetime/src/optimize/run_loop.rs`](../../packages/treetime/src/optimize/run_loop.rs)), where $L_i$ is the joint log-likelihood at iteration $i$ and $\mathit{dp}$ is the convergence threshold. When the active objective includes indels, $L_i$ includes both substitution likelihood from `PartitionSet::marginal_update()` and the tree-level Poisson contribution evaluated with the fixed rate for that loop invocation:

Aggregate likelihood results and histories use `LogLh`; per-site coefficients, derivatives, branch lengths, and solver coordinates remain `f64`. Subtraction between two `LogLh` values produces the scalar convergence delta used below.

- Small change: $|L_i - L_{i-1}| < \mathit{dp}$. Because this uses an absolute difference, it can also accept a small deterioration.
- Two-cycle: $|L_i - L_{i-2}| < \mathit{dp}$ for $i\ge2$.
- Decline after a best iteration: $i\ge2$, $L_i<L_{i-1}$, and $L_{i-1}\ge L_{\mathrm{best}}$.

When the final phase exhausts a positive `max_iter`, it evaluates the last update. If that update changed the topology, the loop fits the new topology once without further topology edits and evaluates it again. Before the final short-edge collapse, the loop restores the best eligible lengths and rates since the last topology change, if any. When cleanup changes the topology after a fit, the first evaluation on that topology is ineligible because the lengths still belong to the preceding topology ([`packages/treetime/src/optimize/loop_history.rs#L38-L64`](../../packages/treetime/src/optimize/loop_history.rs#L38-L64)). Simultaneous per-edge updates need not increase the likelihood: edges whose likelihood depends almost only on their sum, such as a path through nodes whose other subtrees carry no data, overshoot together, and $L_i$ can decline from the first iteration and never trigger the decline condition. Edges joined by a node with exactly two edges are optimized as one sum and do not overshoot ([kb/decisions/optimize-series-edges-joint-sum.md](../decisions/optimize-series-edges-joint-sum.md)).

With `--damping` above 0, the damping schedule applies a floor: $d_i = \max(d^{i+1},\, \texttt{DAMPING\_FLOOR})$ where $\texttt{DAMPING\_FLOOR} = 0.01$, preventing fully undamped late iterations that amplify the sparse discrete jump. The default `--damping` of 0 applies no damping ([kb/decisions/optimize-damping-disabled-by-default.md](../decisions/optimize-damping-disabled-by-default.md)). A NaN/Inf guard breaks immediately on numerical instability.

v1 defaults: `max_iter=10`, `dp=0.1`, matching v0's `optimize_tree_marginal()`.

v0: uses a signed check (`deltaLH < LHtol`) which conflates convergence with worsening. See [v0 erratum](../v0-errata/optimize-signed-convergence-check.md).

Two-cycles have been observed in sparse optimization. The implemented loop combines coordinate-wise edge optimization, damping, topology edits, profile updates, and a fixed indel-rate estimate, so it has not been established as an exact EM algorithm with a monotonicity guarantee.

IQ-TREE's per-round monotonicity check described in <a id="cite-9"></a>[Minh et al. 2020](https://doi.org/10.1093/molbev/msaa015) [[9](#ref-9)].

---

## Edge Collapse (Topology Cleanup)

Canonical edge-collapse operation for zero-length or near-zero-length internal edges. Reparents children to the grandparent, updates branch lengths (summing parent and child), and composes sparse edits by alignment before removing the old sparse entries. Shared across the optimize and prune commands.

v1: `collapse_edge()` in [`packages/treetime/src/optimize/topology/collapse.rs`](../../packages/treetime/src/optimize/topology/collapse.rs).

v0: inline in `prune_short_branches()` at [`packages/legacy/treetime/treetime/treeanc.py#L1475-L1496`](../../packages/legacy/treetime/treetime/treeanc.py#L1475-L1496).

---

## Forward-Pass Zero-Divisor Clamping

The sparse and dense forward-pass marginal divisions floor zero divisors at `f64::MIN_POSITIVE`. This prevents NaN propagation, but also turns a structural zero into a finite contribution and therefore changes impossible-state semantics. `normalize_inplace` returns a uniform distribution for zero-sum or non-finite rows. The scientific policy for these degenerate cases remains unresolved.

v1: `fn divide_out_value()` in [`packages/treetime/src/partition/marginal/shared/normalize.rs#L55-L57`](../../packages/treetime/src/partition/marginal/shared/normalize.rs#L55-L57), applied by the dense forward pass through `fn divide_out()` in the same file and by the sparse forward pass through `fn divide_out_site()` ([`packages/treetime/src/partition/marginal/sparse/message.rs`](../../packages/treetime/src/partition/marginal/sparse/message.rs)).

v0 subtracts the child log message from the log of the parent profile, with a floor of `TINY_NUMBER` on the parent probabilities ([`packages/legacy/treetime/treetime/treeanc.py#L896`](../../packages/legacy/treetime/treetime/treeanc.py#L896)).

---

## Zero-Length Branch Detection (Derivative Sign)

When zero is admissible and all contributions share one [certified decay rate](gtr.md#single-decay-rate-certificate), evaluates the sign of $d\log L/dt$ at zero. With $L_i(t)=\sum_c k_{ic}\exp(\lambda_ct)$, the per-site derivative at zero is $(\sum_c k_{ic}\lambda_c)/(\sum_c k_{ic})$. A negative total derivative implies that zero is optimal only under the unimodality restriction; richer time-reversible models can have multimodal one-dimensional likelihoods.

v1: [`packages/treetime/src/optimize/zero_boundary.rs`](../../packages/treetime/src/optimize/zero_boundary.rs) `is_zero_branch_optimal()`.

v0 does not have an equivalent analytical check. v0 uses `prune_short_branches()` with a compound threshold-and-probability criterion instead.

The model restriction is consistent with the one-dimensional likelihood analysis of <a id="cite-10"></a>[Dinh and Matsen 2017](https://doi.org/10.1214/16-AAP1240) [[10](#ref-10)].

---

## Zero-Length Branch Pruning

Collapses internal edges whose optimal length is zero or near-zero, reparenting children to the grandparent. Creates polytomies. v0 uses a compound criterion: `branch_length < 0.1 * one_mutation AND prob_t(parent_seq, child_seq, 0) > 0.1`.

v0: `prune_short_branches()` at [`packages/legacy/treetime/treetime/treeanc.py#L1475-L1496`](../../packages/legacy/treetime/treetime/treeanc.py#L1475-L1496).

With collapse enabled, `optimize` selects internal edges driven to exactly zero before damping, outside the regraft phase, if their indel term permits zero. After the `optimize` loop and in the `timetree` pre-loop, `fn collapse_short_internal_edges()` in [`packages/treetime/src/optimize/topology/collapse.rs`](../../packages/treetime/src/optimize/topology/collapse.rs) selects eligible internal edges shorter than $0.1/L$ with no substitution or indel. The timetree pre-loop retains nodes with date constraints. In v0, `prob_t()` defaults to `ignore_gaps=True` ([`packages/legacy/treetime/treetime/gtr.py#L751`](../../packages/legacy/treetime/treetime/gtr.py#L751)), so a gap change alone does not prevent collapse. The prune command separately provides `--collapse-short` and `--collapse-empty`.

---

## Shared-Mutation Polytomy Merging

Scans children of polytomy nodes for shared substitutions and, when included, assembled indels. When two or more siblings share mutations, they are grouped under a new internal node whose branch length is the Jukes-Cantor 1969 correction of the pooled p-distance `#shared_mutations / alignment_length` (see [`jukes_cantor_distance()`](../../packages/treetime/src/gtr/jc_distance.rs)). Shared mutations move to the new parent edge; remaining unique mutations stay on child edges. See [the corresponding intentional change](../decisions/prune-merge-jukes-cantor-branch-length.md) for the rationale for correcting the raw ratio.

v1: [`packages/treetime/src/optimize/topology/merge_shared_mutations.rs`](../../packages/treetime/src/optimize/topology/merge_shared_mutations.rs) `merge_shared_mutation_branches()`. `prune --merge-shared-mutations` calls this function. When sibling merging is enabled, `optimize` calls `merge_single_polytomy()` during cleanup after the edge updates ([`packages/treetime/src/optimize/topology/resolve_polytomy.rs#L85`](../../packages/treetime/src/optimize/topology/resolve_polytomy.rs#L85)).

v0: No formal implementation. Design doc describes "ad-hoc scripts" in nextstrain pathogen pipelines.

---

## Stochastic Coalescent Polytomy Resolution

Simulates a backward-in-time coalescent process. Branches without remaining substitutions are ready to coalesce. Other branches must receive mutation events before they can coalesce. The event hazard is integrated across lineage arrivals and changes in the piecewise-constant coalescent rate.

v0: `generate_subtree()` at [`packages/legacy/treetime/treetime/treetime.py#L872-L1010`](../../packages/legacy/treetime/treetime/treetime.py#L872-L1010).

v1: [`packages/treetime/src/timetree/optimization/polytomy/`](../../packages/treetime/src/timetree/optimization/polytomy/). v1 uses consistent mutation weights and stops at the parent bound. See [kb/algo/timetree.md](timetree.md#polytomy-resolution) for the rates and state transitions.

---

## References

- <a id="ref-1"></a>Nocedal, Jorge, and Stephen J. Wright. 2006. _Numerical Optimization._ 2nd ed. Springer. ISBN 978-0-387-30303-1. https://doi.org/10.1007/978-0-387-40065-5 [↩](#cite-1)
- <a id="ref-2"></a>Felsenstein, Joseph. 2003. _Inferring Phylogenies._ Sinauer Associates. ISBN 978-0-87893-177-4. [↩](#cite-2)
- <a id="ref-3"></a>Brent, Richard P. 1973. _Algorithms for Minimization Without Derivatives._ Prentice-Hall. ISBN 0-13-022335-2. https://maths-people.anu.edu.au/brent/pub/pub011.html [↩](#cite-3)
- <a id="ref-4"></a>Press, William H., Saul A. Teukolsky, William T. Vetterling, and Brian P. Flannery. 2007. _Numerical Recipes: The Art of Scientific Computing._ 3rd ed. Cambridge University Press. ISBN 978-0-521-88068-8. https://doi.org/10.1017/CBO9780511811340 [↩](#cite-4)
- <a id="ref-5"></a>Felsenstein, Joseph. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _Journal of Molecular Evolution_ 17(6):368-376. https://doi.org/10.1007/BF01734359 [↩](#cite-5)
- <a id="ref-6"></a>Yang, Ziheng. 2006. _Computational Molecular Evolution._ Oxford University Press. ISBN 978-0-19-856702-8. [↩](#cite-6)
- <a id="ref-7"></a>Burden, Richard L., and J. Douglas Faires. 2010. _Numerical Analysis._ 9th ed. Brooks/Cole. ISBN 978-0-538-73351-9. [↩](#cite-7)
- <a id="ref-8"></a>Sagulenko, Pavel, Vadim Puller, and Richard A. Neher. 2018. "TreeTime: Maximum-Likelihood Phylodynamic Analysis." _Virus Evolution_ 4(1):vex042. https://doi.org/10.1093/ve/vex042 [↩](#cite-8)
- <a id="ref-9"></a>Minh, Bui Quang, Heiko A. Schmidt, Olga Chernomor, Dominik Schrempf, Michael D. Woodhams, Arndt von Haeseler, and Robert Lanfear. 2020. "IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era." _Molecular Biology and Evolution_ 37(5):1530-1534. https://doi.org/10.1093/molbev/msaa015 [↩](#cite-9)
- <a id="ref-10"></a>Dinh, Vu, and Frederick A. Matsen IV. 2017. "The Shape of the One-Dimensional Phylogenetic Likelihood Function." _The Annals of Applied Probability_ 27(1):1-17. https://doi.org/10.1214/16-AAP1240 [↩](#cite-10)

---

## File Index

| File                                                                                                 | Algorithms                                                                             |
| ---------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------- |
| [`packages/treetime/src/optimize/`](../../packages/treetime/src/optimize/)                           | Newton-Raphson, Brent, grid search, likelihood eval, damping, convergence, zero-detect |
| [`packages/treetime/src/prune/`](../../packages/treetime/src/prune/)                                 | Shared-mutation merging                                                                |
| [`packages/treetime/src/timetree/optimization/`](../../packages/treetime/src/timetree/optimization/) | Stochastic temporal polytomy resolution                                                |
| [`packages/treetime/src/optimize/topology/`](../../packages/treetime/src/optimize/topology/)         | Edge collapse (shared)                                                                 |
| [`packages/treetime/src/partition/`](../../packages/treetime/src/partition/)                         | Forward-pass zero-divisor clamping, normalize_inplace                                  |
| [`packages/treetime-grid/src/`](../../packages/treetime-grid/src/)                                   | Interpolation on uniform grids                                                         |
