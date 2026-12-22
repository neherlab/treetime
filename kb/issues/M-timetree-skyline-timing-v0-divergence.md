# Timetree skyline coalescent timing diverges from v0

v0 and v1 apply the skyline coalescent prior at different points of the refinement loop, and only v0 disables the early convergence exit in skyline mode. No decision records either difference.

## v0 behavior

- Inside the loop, every iteration except the last uses a constant $T_c$ prior; only the last iteration (`niter == max_iter - 1`) fits and applies the skyline: `if Tc == 'skyline' and niter < max_iter - 1: tmpTc = 'const'` ([packages/legacy/treetime/treetime/treetime.py#L312-L315](../../packages/legacy/treetime/treetime/treetime.py#L312-L315))
- The loop never stops early in skyline mode: the convergence check requires `Tc != 'skyline'` ([packages/legacy/treetime/treetime/treetime.py#L374](../../packages/legacy/treetime/treetime/treetime.py#L374)), so a skyline run always performs `max_iter` iterations

## v1 behavior

- The init phase fits the skyline to the expected lineage counts of the Gaussian node marginals or, if unavailable, a prior-free time pass (`fn initialize()` [packages/treetime/src/timetree/init.rs#L28](../../packages/treetime/src/timetree/init.rs#L28), fit at [packages/treetime/src/timetree/init.rs#L127-L133](../../packages/treetime/src/timetree/init.rs#L127-L133)), and every loop round re-fits it before the round runs ([packages/treetime/src/timetree/refinement_loop.rs#L44](../../packages/treetime/src/timetree/refinement_loop.rs#L44)), from the expected lineage counts of the posteriors of the previous round ([packages/treetime/src/timetree/refinement_loop.rs#L58](../../packages/treetime/src/timetree/refinement_loop.rs#L58)), so every round uses a skyline prior
- No skyline step runs after the loop
- The early convergence exit applies in skyline mode as in every other mode (`fn TimetreeOptimizer::next_iter()` [packages/treetime/src/timetree/convergence/optimizer.rs#L35](../../packages/treetime/src/timetree/convergence/optimizer.rs#L35)), so a skyline run can stop before `max_iter` with a skyline fitted to times that v0 would have refined further

- Smoothing strength: the skyline objective adds a penalty on $z_i = \ln T_{c,i}$ with stiffness $s$ (default 2 in both versions), $\frac{s}{2} \sum_i (z_{i+1} - z_i)^2$ in v1 (`fn skyline_cost()` in `packages/treetime/src/coalescent/skyline.rs`) and $s \sum_i (z_{i+1} - z_i)^2$ in v0 ([packages/legacy/treetime/treetime/merger_models.py#L312](../../packages/legacy/treetime/treetime/merger_models.py#L312)), so the v1 penalty coefficient is half as large at the same default. [kb/decisions/coalescent-skyline-convex-log-tc.md](../decisions/coalescent-skyline-convex-log-tc.md) does not record the factor. On simulated data with known $T_c$ the v1 skyline is nearly unbiased (`keep-skyline-fixed`, $L = 10^4$, 30 runs on 2026-10-24: mean log bias +0.023, band coverage 0.97)
- Shape of $T_c$: v1 is piecewise constant on equal-width segments; v0 interpolates between evenly spaced points ([packages/legacy/treetime/treetime/merger_models.py#L305](../../packages/legacy/treetime/treetime/merger_models.py#L305))

## Impact

For datasets where the skyline shape deviates from a constant $T_c$, the intermediate node times differ from v0 because each v1 round already conditions on the skyline. A skyline run that converges early performs fewer iterations than v0, so final node times and the fitted skyline may differ.

## Investigation needed

> [!IMPORTANT]
> **Investigation required.** Run v0 and v1 on a dataset with population size variation (e.g. `flu/h3n2/200` with `--coalescent skyline`)
> Compare node times, the fitted skyline, and the iteration count to determine whether the differences are measurable

> [!IMPORTANT]
> **Decision required.** For each difference above (schedule, early exit, penalty factor), decide whether to match v0 or record an intentional change.

## Related

- `kb/decisions/coalescent-skyline-convex-log-tc.md`
- `kb/issues/N-coalescent-skyline-extrapolation-policy-undecided.md`
- `kb/issues/N-coalescent-skyline-quadrature-contract-undecided.md`

## Proposed implementation plan

The cited v1 locations are current: the skyline is fitted in `fn round_models()` before each round ([packages/treetime/src/timetree/refinement_loop.rs#L43-L44](../../packages/treetime/src/timetree/refinement_loop.rs#L43-L44)), and `fn TimetreeOptimizer::next_iter()` has no skyline case.

1. Measure, as listed under Investigation needed: v0 and v1 on `data/flu/h3n2/200` and one more dataset with a varying population size (`data/dengue/500`), `--coalescent skyline`, same `--max-iter`; compare node times, the fitted skyline, and the iteration count. Repeat v1 with the early exit off to separate the two schedule effects
2. Measure the stiffness factor alone: compare v1 with stiffness 2 and 4. Compare the latter with v0 with stiffness 2 on the same input, which removes the factor 2 of the penalty
3. Present the measured differences to the team; each of the three differences (schedule, early exit, penalty factor) needs a user decision: match v0, or record an intentional change in [kb/decisions/coalescent-skyline-convex-log-tc.md](../decisions/coalescent-skyline-convex-log-tc.md)
4. For each "match v0" outcome: use a constant $T_c$ prior in `fn round_models()` for all rounds but the last; skip the early exit in `fn TimetreeOptimizer::next_iter()` in skyline mode; use $s \sum_i (z_{i+1} - z_i)^2$ in `fn skyline_cost()` with its gradient and Hessian in `solve_log_tc()`
5. Tests: a unit test of `fn skyline_cost()` against a hand-computed penalty on three segments; a test that a skyline run performs `max_iter` rounds when the early exit is off; validate node times against v0 on the datasets of step 1 within the parity tolerance of the project
