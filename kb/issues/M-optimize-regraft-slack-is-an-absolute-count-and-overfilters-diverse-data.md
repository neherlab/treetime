# The regraft slack is an absolute substitution count, so it overfilters diverse alignments

`--regraft-slack K` keeps only the branches where attaching the pruned subtree costs at most `K` substitutions more than the best place in the neighbourhood (`parsimony_targets()`, [`packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs#L24-L70`](../../packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs#L24-L70)). `K` is a count, not a fraction of the divergence involved, so the same value is a loose filter on data where attachment costs are small and a very tight one where they are large.

On `data/lassa/L/50` (40 sequences, 51.5% of sites variable), radius 8 with 30 iterations:

| | log-likelihood | parsimony | places scored |
|---|---|---|---|
| `--regraft-slack 1` | −84,128.5 | 16,466 | 665 |
| no slack | **−83,029.6** | **15,884** | 2,239 |

The filter costs **1,099 log units and 582 substitutions** for a threefold saving in scored places. It also makes the radius irrelevant: radius 2, 8 and 16 give bit-identical likelihoods on the same 665 places, because the filter removes the candidates the wider neighbourhood would have added. At 184 and 414 sequences the filtered arms do not finish (see below), and the unfiltered arm is 4,388 and 6,033 log units above the native build.

This is the opposite of the measurement that justified the default. [kb/reports/2026-12-15-parsimony-candidate-filter.md](https://github.com/neherlab/treetime/blob/3cba229e235a8c214ee9e22313b95f88b822dc02/kb/reports/2026-12-15-parsimony-candidate-filter.md) found slack 1 keeping 100% of the gain on mpox at 79% of the time, and the December 19 sweep found it absorbing a radius widened from 2 to 8 on `ncov/5000` for 12% more scored places. Both are low-divergence sets where a one-substitution allowance is generous relative to the spread of attachment costs; on Lassa it is not.

## Fix direction

- Scale the allowance with the divergence of the data rather than fixing it: a fraction of the best attachment cost, or of the subtree's distance to its neighbourhood, so that `K` means the same thing across datasets. CMAPLE scales its own thresholds by `log(L)` for the same reason (`setupBlengthThresh`, `tree/tree.cpp:301`).
- Measure on `lassa/L/200` and `lassa/L/500` as well as the low-divergence sets, since the two regimes want opposite settings.
- Until then, document that `--regraft-slack` suits low-divergence data and should be left unset on diverse alignments. It is already unset by default; the benchmarks, not the defaults, are what used it everywhere.
- Relates to the choice of a divergence budget in [kb/proposals/regraft-search-schedule.md](../proposals/regraft-search-schedule.md), which proposes measuring the neighbourhood in substitutions for the same reason.

## Evidence

- [kb/reports/2026-12-19-lassa-tree-building-benchmark.md](../reports/2026-12-19-lassa-tree-building-benchmark.md), full tables
- binary `implicit-node-seqs-clean` at `ee53684c7`, release build, 8 threads, seed 1
- run directories `.out/bench-large/sweep/lassa_*`

## Impact

On diverse data the filter discards most of the gain the regraft step exists to deliver, and it hides the effect of `--regraft-radius` entirely, so tuning the radius on such data measures nothing.
