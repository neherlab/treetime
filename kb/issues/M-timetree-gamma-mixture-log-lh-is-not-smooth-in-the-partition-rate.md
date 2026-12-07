# The log-likelihood of a gamma mixture is not smooth in the partition rate

The model update of each `timetree` round fits the partition rates at the maximum of the likelihood under a site-weighted mean of 1 ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md#steps-of-the-model-update)). For a partition with `--gamma-categories`, the log-likelihood as a function of μ (`ReconstructionRef::rate_log_lh()`, which calls `fn dense_mixture_log_lh()` or `fn sparse_mixture_log_lh()`) changes in steps or carries noise of about 1e-4 nats. The multiplier search then cannot bring the site-weighted mean of the rates to 1 within its tolerance of 1e-7, stops at its iteration limit, and leaves partitions away from the stationary point of the constrained maximum. The same partitions without gamma categories give smooth log-likelihoods.

## Evidence

`treetime timetree --config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partition-by codon-positions --gamma-categories 4 --branch-length-mode marginal --max-iter 10 --jobs 4 --seed 42`, with a probe that evaluates the log-likelihood of each partition at μ (1 ± 1e-4) after the model update:

| Round | Multiplier evaluations | Site-weighted mean when the search stopped | Slope of ℓ_p per site, cp1, cp2, cp3, noncoding |
| ----- | ---------------------- | ------------------------------------------ | ----------------------------------------------- |
| 1     | 6                      | within 1e-7                                | -0.021669, -0.021669, -0.021796, -0.021669      |
| 2     | 30                     | 0.999935                                   | -0.08170, -0.08187, -0.08152, -0.08451          |
| 3     | 32                     | 1.0000053                                  | -0.14459, -0.14451, -0.14457, -0.12357          |

- The second difference of ℓ_p at a step of 1e-4 in ln μ is positive (no curvature) for 3 of the 4 partitions in round 2, and the standard error of ln μ of cp3 from the same second difference is 5.8e-3 and 7.3e-3 in two runs at rates that differ by 1e-7. A second difference of about 3e-4 nats at that step changes this much only when ℓ_p carries noise of about 1e-4 nats
- The same runs without gamma categories reach the stationary point in 4 multiplier evaluations per round: the slopes per site of the 4 partitions agree within a relative 2e-5
- The measurement of the model update of each round found the same effect before the constrained fit: a Newton search of the constrained maximum on the gamma run did not converge, and its log-likelihood moved by about 0.1 nats between iterations

The model update took 420 s per round against 31 s before the constrained fit, with a limit of 60 multiplier iterations. The limit is now 10.

> [!IMPORTANT]
> **Investigation required.** The source of the steps or the noise. Evaluate `rate_log_lh()` of one partition of the gamma run on a grid of 200 rates within ±1e-3 of its rate after round 2, for the dense and the sparse representation, and compare with the same partition without gamma categories. Candidates to check: thresholds or floors inside the mixture passes (zero-length edges, minimum branch lengths, profile floors), and the category rates of `GammaRates` at the current μ.

## Validation

On the gamma run above, the multiplier search meets its tolerance in each round with at most 6 evaluations, and the slopes per site of the partitions agree within a relative 1e-4.
