# Chapter 9: The iteration loop -- putting it all together

Previous: [Chapter 8: Initial estimation](8-initial-estimation.md)

## The alternating optimization framework

Tree refinement alternates between two interdependent operations:

- E-step: Given branch lengths, compute ancestral state distributions via marginal reconstruction ([Chapter 4](4-ancestral-reconstruction.md)). This is Felsenstein's pruning algorithm running backward and forward.
- M-step: Given ancestral state distributions, optimize each branch length via Brent's method or Newton-Raphson ([Chapter 5](5-branch-length-optimization.md)).

Undamped EM guarantees monotone likelihood increase per iteration (Dempster, Laird, and Rubin 1977). The sequence converges to a stationary point of the likelihood surface (Wu 1983). Meng and Rubin (1993) proved that updating parameter blocks sequentially (ECM -- Expectation Conditional Maximization) preserves EM's convergence guarantees.

The v1 loop optimizes all edges at once from one set of messages and edits the topology, so it does not carry the formal EM monotonicity guarantee. It stops on small changes, two-cycles, and declines of the likelihood, and it returns the best iteration.

## Why it oscillates

Changing all branch lengths in one sweep shifts the ancestral distributions, which shifts the optimal branch lengths in the next sweep. The optimization bounces between two nearby configurations. This is the same phenomenon Young (1954) characterized for the Gauss-Seidel method in linear systems.

## Damping

**Exponential damping** blends new branch lengths with old ones after each sweep:

```
f = max(d^(i+1), DAMPING_FLOOR)
bl_damped = bl_new * (1 - f) + bl_old * f
```

where `d` is the damping factor, `DAMPING_FLOOR = 0.01` in v1 (v0 has no floor), and `i` is the 0-based iteration index. v0 uses `d = 0.75`. v1 applies no damping by default (`--damping 0`), because it optimizes edges in series as one sum, which removes the main cause of the oscillation ([kb/decisions/optimize-damping-disabled-by-default.md](../../decisions/optimize-damping-disabled-by-default.md)). The table shows the weights for `d = 0.75`.

| Iteration | New weight | Old weight |
| --------- | ---------- | ---------- |
| 0         | 0.250      | 0.750      |
| 1         | 0.438      | 0.562      |
| 2         | 0.578      | 0.422      |
| 5         | 0.822      | 0.178      |
| 10        | 0.958      | 0.042      |

Early iterations take conservative steps. Later iterations approach the full update. The old-value weight decays exponentially, ensuring convergence to the same fixed point as undamped optimization.

Damping is analogous to **under-relaxation** in SOR (Successive Over-Relaxation, Young 1954). The analogy is informal -- SOR theory applies to linear systems, while phylogenetic optimization is nonlinear. The v0 value `d = 0.75` is empirically chosen, not derived from spectral analysis. The damping factor `d = 0.75` corresponds to relaxation parameter `omega = 0.25`.

## The five loops

### Loop 1: v0 `optimize_tree` (joint mode)

```
Initial: reconstruct ancestral sequences (+ infer GTR on request), optimize_branch_lengths_joint()
Loop (max_iter=5):
  1. prune_short_branches()           <-- topology cleanup inside loop
  2. reconstruct_anc()                <-- E-step
  3. if N_diff < 1: break
  4. optimize_branch_lengths_joint()  <-- M-step (no damping)
```

v0 code: [`packages/legacy/treetime/treetime/treeanc.py#L1384-L1473`](../../../packages/legacy/treetime/treetime/treeanc.py#L1384-L1473)

### Loop 2: v0 `optimize_tree_marginal`

```
Loop (max_iter=10, damping=0.75):
  1. for each node: compute damped branch length   <-- M-step with inline damping
  2. infer_ancestral_sequences()                    <-- E-step
  3. if delta_LH < LHtol: break
Then:
  prune_short_branches()                            <-- topology cleanup after loop
```

v0 code: [`packages/legacy/treetime/treetime/treeanc.py#L1297-L1360`](../../../packages/legacy/treetime/treetime/treeanc.py#L1297-L1360)

### Loop 3: v0 `_run` (timetree)

```
Before the loop: optimize_tree(max_iter=1)       <-- with pruning of short branches
Loop (max_iter):
  1. add_coalescent_model(Tc)
  2. relaxed_clock()
  3. resolve_polytomies(stochastic_resolve)
     if polytomies resolved:
       prepare_tree()
       if branch_length_mode != 'input':
         optimize_tree(max_iter=0, prune_short=False)
  4. if any of 1-3 applied:
       make_time_tree()
       infer_ancestral_sequences()
     else:
       infer_ancestral_sequences()
       make_time_tree()
  5. converge when ndiff == 0 AND n_resolved == 0 AND Tc is not a skyline
```

After a resolution, v0 skips `optimize_tree()` in input mode. With `max_iter=0`, [marginal mode](../../../packages/legacy/treetime/treetime/treeanc.py#L1297-L1308) infers ancestral states but runs no branch-length iteration. [Joint mode](../../../packages/legacy/treetime/treetime/treeanc.py#L1450-L1458) optimizes lengths once before the loop. Neither call prunes short branches.

v0 code: [`packages/legacy/treetime/treetime/treetime.py#L307-L376`](../../../packages/legacy/treetime/treetime/treetime.py#L307-L376)

### Loop 4: v1 `run_optimize_loop`

```
Before the loop:
  guess_initial_branch_lengths()                   <-- missing or invalid lengths only, by default
  estimate the indel rate                          <-- fixed for the loop
Loop (max_iter):
  1. evaluate()                                    <-- E-step: marginal_update() + indel term
     stop when |delta_LH| < dp, on a two-cycle, on a decline after the best iteration, or on a non-finite value
  2. regraft_in_loop()                             <-- only with --regraft-radius
  3. optimize_edge_lengths()                       <-- M-step (Brent or Newton per edge)
  4. find_zero_optimal_internal_edges()            <-- record zero-optimal edges
  5. apply_damping(damping)                        <-- post-pass damping, off by default
  6. prune_and_merge_in_loop(zero_optimal_edges)   <-- topology cleanup
  7. update_partition_rates()                      <-- relative rates of several partitions
After the loop:
  restore the iteration with the highest likelihood since the last topology change
  collapse_short_internal_edges()                  <-- edges below 0.1/L without a state change
```

Zero-optimal edges are identified after the M-step but before damping (step 4), because damping blends the zero values with old branch lengths and obscures the optimizer's decision. Damping applies to all edges (step 5). Then `prune_and_merge_in_loop` overrides the damped values for zero-optimal edges back to zero, collapses them, and merges shared mutations and hoists reversions in polytomies (sparse partitions only).

With `--regraft-radius`, the loop runs twice: a regraft phase on the sequence likelihood alone, then a final phase with the indel term and without merges, hoists, or regrafts.

v1 code: `fn run_optimize_loop` [packages/treetime/src/optimize/run_loop.rs#L34-L107](../../../packages/treetime/src/optimize/run_loop.rs#L34-L107), one iteration in `fn optimize_iteration` [packages/treetime/src/optimize/run_loop.rs#L251-L333](../../../packages/treetime/src/optimize/run_loop.rs#L251-L333), stop rules in `fn stop_reason` [packages/treetime/src/optimize/loop_history.rs#L108-L127](../../../packages/treetime/src/optimize/loop_history.rs#L108-L127)

### Loop 5: v1 timetree refinement

```
Before the loop:
  run_pre_loop()                               <-- one damped ML step per rerooting, collapse of short edges
  infer_initial_lineages()                     <-- expected lineage counts, frozen for the prior
  blend_clock_branch_lengths(damping=1.0)      <-- seed the constrained lengths

Loop (convergence-controlled):
  1. round_models()                            <-- fit Tc to the current expected counts, if the mode
                                                   optimizes it; prior and merger rate from the frozen counts
  2. relax_clock()
  3. capture_node_times() + capture_ancestral_states()
  4. refine_topology()                         <-- stochastic coalescent sweep, clock lengths undamped,
                                                   then a prior rebuilt with the new mergers
  5. refresh_times()
       marginal_update()                       <-- E-step, along clock-constrained lengths
       update_models()                         <-- substitution models and partition rates
       run_timetree(prior)                     <-- re-infer node times
       blend_clock_branch_lengths(damping=0.5) <-- constrained M-step, damped
  6. measure_node_time_change()                <-- convergence signal
  7. update_clock_model()                      <-- marginal likelihood of the node times with a coalescent
                                                   prior, else regression
```

v1 code: `fn refinement_round` [packages/treetime/src/timetree/round.rs#L39-L70](../../../packages/treetime/src/timetree/round.rs#L39-L70), driven by `fn run_refinement_loop` [packages/treetime/src/timetree/refinement_loop.rs#L15-L86](../../../packages/treetime/src/timetree/refinement_loop.rs#L15-L86)

The M-step is *constrained*: rather than optimizing each branch length freely, step 5 sets it to
`mu * gamma * dt` over the inferred times, and step 5 of the next round propagates profiles along
that. Without it nothing in the loop writes substitution-space lengths, the marginal update is
idempotent across rounds, and the loop runs exactly once. See
[timetree-clock-constrained-profile-propagation.md](../../decisions/timetree-clock-constrained-profile-propagation.md).

Step 1 keeps the coalescent's two uses of $k(t)$ apart: the prior is built from counts frozen
before the loop, and frozen again after a round that changed the topology, while $T_c$ and the
reported likelihood use the expected counts of the current node times. Deriving both from the
current times makes the prior self-referential and the loop does not converge, see
[timetree-frozen-lineage-counts-for-coalescent-prior.md](../../decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md).

## Cross-loop comparison

| Aspect                       | v0 joint    | v0 marginal     | v0 timetree                                 | v1 optimize                              | v1 timetree                              |
| ---------------------------- | ----------- | --------------- | ------------------------------------------- | ---------------------------------------- | ---------------------------------------- |
| Prune zero-length            | Inside loop | After loop      | Before the loop                             | Inside loop, short edges after it        | Before the loop                          |
| Polytomy resolution          | N/A         | N/A             | Greedy or stochastic                        | Merge and hoist after prune              | Stochastic                               |
| Damping                      | None        | Inline per-edge | None                                        | Post-pass blending, off by default       | Flat 0.5 on clock lengths                |
| Convergence                  | N_diff < 1  | delta_LH < tol  | ndiff==0 AND n_resolved==0, never a skyline | abs(delta_LH) < dp, two-cycle, or decline | max node-time change AND n_resolved == 0 |
| Branch re-opt after topology | N/A         | N/A             | Yes                                         | Next iteration                           | Constrained, not free                    |

## Implementation notes

The topology cleanup in Loop 4 identifies zero-optimal edges before damping rather than after. This avoids using damped branch lengths as the pruning criterion: damping blends zero with the old value, so a damped zero-optimal edge has a small positive branch length that does not reflect the optimizer's actual decision. The recorded zero-optimal edge keys are used after damping to override the damped values back to zero and collapse the edges.

## Convergence theory

The undamped EM guarantee (Dempster, Laird, and Rubin 1977; Wu 1983) ensures monotonic likelihood increase per iteration. Tseng (2001) extends this to block coordinate descent. Wright (2015) surveys convergence rates. The v1 loop does not carry this guarantee, see [the framework above](#the-alternating-optimization-framework).

The **resolution threshold** of v0's greedy polytomy resolution (0.05) and the **pruning criterion** of v0 (branch length < 0.1/L AND zero-distance probability > 0.1) are heuristic safeguards against the star tree paradox (Steel and Penny 2000) -- they prevent the optimizer from endlessly creating and collapsing structure at the resolution boundary.

## References

- Dempster, A. P., N. M. Laird, and D. B. Rubin. 1977. "Maximum Likelihood from Incomplete Data Via the EM Algorithm." _JRSS:B_ 39(1):1-38. https://doi.org/10.1111/j.2517-6161.1977.tb01600.x
- Wu, C. F. J. 1983. "On the Convergence Properties of the EM Algorithm." _Ann. Stat._ 11(1):95-103. https://projecteuclid.org/journals/annals-of-statistics/volume-11/issue-1/On-the-Convergence-Properties-of-the-EM-Algorithm/10.1214/aos/1176346060.full (DOI: https://doi.org/10.1214/aos/1176346060)
- Meng, X.-L., and D. B. Rubin. 1993. "Maximum Likelihood Estimation via the ECM Algorithm." _Biometrika_ 80(2):267-278. https://doi.org/10.1093/biomet/80.2.267
- Young, D. M. 1954. "Iterative Methods for Solving Partial Difference Equations." _Trans. Amer. Math. Soc._ 76(1):92-111. https://doi.org/10.1090/S0002-9947-1954-0059635-7
- Tseng, P. 2001. "Convergence of a Block Coordinate Descent Method." _J. Optim. Theory Appl._ 109(3):475-494. https://doi.org/10.1023/A:1017501703105
- Wright, S. J. 2015. "Coordinate Descent Algorithms." _Math. Program._ 151(1):3-34. https://doi.org/10.1007/s10107-015-0892-3
- Steel, M., and D. Penny. 2000. "Parsimony, Likelihood, and the Role of Models." _Mol. Biol. Evol._ 17(6):839-850. https://doi.org/10.1093/oxfordjournals.molbev.a026364
- Sagulenko, P., V. Puller, and R. A. Neher. 2018. "TreeTime." _Virus Evol._ 4(1):vex042. https://doi.org/10.1093/ve/vex042
