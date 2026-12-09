# The rate step of later gamma rounds stops off the unit mean

The model update of each `timetree` round fits the partition rates at the maximum of the likelihood under a site-weighted mean of 1 ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md#steps-of-the-model-update)). With `--gamma-categories 4` on `data/dengue/2000`, the search meets its tolerance of 1e-7 in rounds 1 and 2, but from round 3 on it stops at its limit of 10 root iterations with a site-weighted mean up to 6.5e-2 away from 1 before the division, and the partitions are then away from the stationary point of the constrained maximum. The log-likelihood of each partition is smooth in μ: the steps of the threshold fold of sparse messages are gone, because the likelihood pass folds a site only above 1 - 1e-15.

## Evidence

`treetime timetree --config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partitions codon-positions --gamma-categories 4 --branch-length-mode marginal --max-iter 10 --jobs 4 --seed 42`, with a probe that prints each multiplier λ with its rates and the slope dℓ_p/dμ per site at the final rates (equal for all partitions at the constrained maximum):

| Round | Site-weighted mean at λ = 0 | Multipliers | Mean before the division | Slopes per site of cp1, cp2, cp3, non-coding |
| ----- | --------------------------- | ----------- | ------------------------ | -------------------------------------------- |
| 1     | 0.981                       | 9           | 1 + 7.1e-8               | -0.021864, -0.021865, -0.021864, -0.021865   |
| 2     | 0.909                       | 8           | 1 + 2.4e-8               | -0.081299, -0.081298, -0.081298, -0.081299   |
| 3     | 0.846                       | 12          | 1 - 4.4e-5               | -0.14435, -0.14428, -0.14429, -0.14425       |
| 4     | not traced                  | 12          | 1 - 4.7e-2               | -0.264, -0.187, -0.188, -0.151               |

A run with the threshold fold at 1 - 1e-4 gives the same pattern, with means of 1 - 2.3e-3, 1 - 4.2e-2 and 1 - 6.5e-2 in rounds 3 to 5. The same run without `--gamma-categories` keeps the mean at λ = 0 between 0.956 and 0.982 in all 5 traced rounds and meets the tolerance with 4 to 12 multipliers.

The trace of round 3 shows two mechanisms:

- **Drift of the free mean**: the unconstrained rates fall in each gamma round (mean 0.981, 0.909, 0.846), so the constraint needs a multiplier further below 0 each round (λ = -0.022, -0.081, -0.145)
- **Jump of the non-coding rate**: for λ < 0, the search of the non-coding partition (550 sites) finds no maximum of ℓ_p(μ) - λ w_p μ near its rate once λ passes about -0.15 and moves to the upper limit μ = Σ w / w_p = 19.5. The excess of the mean as a function of λ jumps from below 0 to +0.88 there, and the root of the continuous branch lies at λ ≈ -0.1446, next to the jump. The `BrentRoot` solver reaches the root on such a function at about the speed of bisection and stops after 10 iterations at a mean of 1 + 8.9e-4 at λ = -0.1448. The decision lists this case: where saturation makes ℓ_p convex, no multiplier meets the constraint

> [!IMPORTANT]
> **Investigation required.** The cause of the drift of the free mean with gamma categories. The rates are fitted on the clock lengths of the round, and the clock-rate step owns the overall scale, so a free mean that falls in each round means that the clock lengths grow relative to the substitutions that the gamma model explains. Trace the clock rate, the gamma shapes, and the free mean of each round of the gamma run, and compare with the run without gamma categories.

> [!IMPORTANT]
> **Decision required.** How the rate step treats a partition whose maximizer jumps to its bound. Options: (a) a solver on λ that uses the derivative dμ_p/dλ = w_p / ℓ_p''(μ_p) on the continuous branch and stops at the jump, (b) a direct maximization of Σ_p ℓ_p(μ_p) on the constraint surface, which needs no multiplier, (c) more root iterations, at about 45 s per multiplier on this run. Each multiplier evaluation costs one rate search per partition, so the choice also sets the round time ([N-timetree-model-update-dominates-the-round-time.md](N-timetree-model-update-dominates-the-round-time.md)).

The inner rate search of a partition (`fn RateProblem::rate_at()` in [packages/treetime/src/optimize/constrained_rates.rs](../../packages/treetime/src/optimize/constrained_rates.rs)) also limits the precision: in round 2 of the run without gamma, multipliers 1e-8 apart give means that differ by up to 1e-6, above the tolerance of 1e-7, and the search ends at 12 multipliers with a mean of 1 - 9.9e-8.

## Validation

On the gamma run above, the multiplier search meets its tolerance in each of the 10 rounds, and the slopes per site of the partitions agree within a relative 1e-4.
