# Normalized partition rates of a timetree round differ from the constrained maximum

The model update of each `timetree` round fits the partition rates μ_p freely on the clock branch lengths of the round, then divides them by their site-weighted mean m ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md#steps-of-the-model-update)). The clock rate and the clock lengths keep their values, so the division changes the likelihood whenever m is other than 1. The decision assumes that the divided free fit equals the maximum of Σ_p ℓ_p(μ_p) under the constraint Σ_p w_p μ_p = Σ_p w_p. That holds in the Poisson regime, where ℓ_p = k_p ln μ_p - μ_p E_p. On `data/dengue/2000` with codon-position partitions the two differ by a visible part of the rate uncertainty, and with gamma rate categories by several standard errors.

## Evidence

`treetime timetree --config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partition-by codon-positions --branch-length-mode marginal --max-iter 10 --seed 42`, without and with `--gamma-categories 4`. The constrained maximum was searched at round 10 with W, π, α and the clock lengths held at their values after the model update of that round. SE is the standard error of ln μ_p from the curvature of ℓ_p at the maximum.

| Quantity                                    | without gamma              | `--gamma-categories 4`       |
| ------------------------------------------- | -------------------------- | ---------------------------- |
| m at rounds 1, 5, 10                        | 0.983, 0.980, 0.973        | 0.983, 0.825, 0.889          |
| \|Δ ln μ_p\| / SE, cp1, cp2, cp3, noncoding | 0.100, 0.116, 0.046, 0.383 | 4.74, 0.29, 2.72, 8.38       |
| Log-likelihood gap                          | 0.083                      | 24.06 or more                |
| Stationarity: spread of (∂ℓ_p/∂μ_p) / w_p   | 2e-9 relative              | 3.5 % (search not converged) |

Without gamma, the Newton search converged in 9 iterations. With gamma, it did not converge in 30 iterations, so the exact maximum and the Δ values of that column are not final. Its best point satisfies the constraint to 1.6e-6 and is 24.06 log-likelihood units above the normalized rates, so the gap is a lower bound. In both runs the Lagrange multiplier is negative: the summed likelihood rises when all rates fall together, which matches m < 1.

## Locations

- `fn update_partition_models()` [packages/treetime/src/optimize/partition_models.rs#L23](../../packages/treetime/src/optimize/partition_models.rs#L23): the free rate step, then the division
- `fn step_partition_rates()` [packages/treetime/src/optimize/partition_rates.rs#L36](../../packages/treetime/src/optimize/partition_rates.rs#L36) and `fn normalize_partition_rates()` [packages/treetime/src/optimize/partition_rates.rs#L87](../../packages/treetime/src/optimize/partition_rates.rs#L87)

## Options

- **Constrained rate step**: maximize Σ_p ℓ_p(μ_p) under Σ_p w_p μ_p = Σ_p w_p in the rounds. The objective is separable, so for a multiplier λ each μ_p(λ) maximizes ℓ_p(μ) - λ w_p μ in one dimension, and a root search on λ meets the constraint. Each λ step costs one rate search per partition, so the run time of the model update grows ([N-timetree-model-update-dominates-the-round-time.md](N-timetree-model-update-dominates-the-round-time.md))
- **No rate step in the rounds**: keep the rates of the passes before the rounds, which scale the branch lengths with m and are therefore exact, and fit only W, π and α in the rounds
- **Keep the normalized free fit** and record its error in the decision

## Validation

On the dengue runs above, the written rates of the last round satisfy the stationarity condition (equal (∂ℓ_p/∂μ_p) / w_p) to the tolerance of the search, and a unit test on two partitions with saturation, where the normalized free fit and the constrained fit differ, checks the constrained rates against a closed-form or high-precision maximum.
