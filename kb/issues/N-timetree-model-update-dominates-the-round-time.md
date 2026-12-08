# The model update takes most of the time of a timetree round

The model update of each `timetree` round ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)) adds a count of expected transitions, a GTR fit, the rate and shape steps, and one marginal update to every round. On datasets with several partitions it takes most of the round time.

## Evidence

`treetime timetree --branch-length-mode marginal --max-iter 10 --seed 42` before and after the model update was added, both runs at the same time on one host. The time of the update runs from its log line "Updating the substitution models" to the start of the time inference of the round.

| Dataset                                                     | s/round before | s/round after | Model update s/round | CPU time of the run, after/before |
| ----------------------------------------------------------- | -------------- | ------------- | -------------------- | --------------------------------- |
| `data/flu/h3n2/200`                                         | 0.09           | 0.11          | 0.01                 | 1.0                               |
| `data/ebola/362`                                            | 0.18           | 0.56          | 0.38                 | 1.7                               |
| `data/dengue/2000`, codon positions                         | 2.61           | 9.47          | 6.31                 | 2.0                               |
| `data/dengue/2000`, codon positions, `--gamma-categories 4` | 123            | 176           | 49.8                 | 1.15                              |

The dengue runs used `--config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partitions codon-positions`. The gamma run shared a host with load 22 to 40, and its rounds took 80 to 297 s.

### Steps of the update

Timestamps of each step in rounds 1 to 3 of the dengue run without gamma on a quiet host, before the constrained rate fit. The round took 5.6 s:

| Step | Time per round | Location |
| --- | --- | --- |
| Expected transition counts | 1.2 s | `PartitionSet::transition_counts()` |
| W and π fit | below 1 ms | `fn infer_gtr_group()` |
| Rate and α steps | 2.3 s, 16 to 29 likelihood evaluations per partition | `fn step_partition_rates()` |
| Marginal update | 0.2 s | `PartitionSet::marginal_update()` |

With gamma categories, round 1 of the same run spent 6.4 s on the counts and 15.3 s on the rate and α steps.

### Constrained rate fit

The rate step now fits the rates at the maximum under a site-weighted mean of 1, with a search over a multiplier that runs one rate search per partition for each multiplier, 4 multipliers per round on the dengue run without gamma. The four runs below ran at the same time on one loaded host, so only the ratios count:

| Dataset | s/round before | s/round after | Update s/round before | Update s/round after |
| --- | --- | --- | --- | --- |
| `data/dengue/2000`, codon positions | 9.4 | 20.0 | 6.1 | 15.6 |
| same, `--gamma-categories 4` | 110 | 511 (rounds 1 to 3) | 31 | 421 |

The gamma run used up to 32 multipliers per round, because its log-likelihood stepped by about 1e-4 nats in μ through the threshold fold of sparse messages; the search now stops after 10. Since the likelihood pass folds a site only above 1 - 1e-15, the log-likelihood is smooth, rounds 1 and 2 need 9 and 8 multipliers, and later rounds reach the limit for another reason ([M-timetree-rate-step-stops-off-the-unit-mean-in-later-gamma-rounds.md](M-timetree-rate-step-stops-off-the-unit-mean-in-later-gamma-rounds.md)). The exact fold makes each multiplier about 1.5 times as expensive: in round 1 of two concurrent runs on a quiet host, the rate step took 88 s for 6 multipliers with the fold at 1 - 1e-4 and 204 s for 9 multipliers with the fold at 1 - 1e-15.

## Fix

Fewer likelihood evaluations per rate search (a start from the rate that the last two multipliers predict, a wider tolerance where the likelihood is noisy) and a cheaper count of expected transitions.

## Validation

A model update that takes less time than the time inference of its round on the datasets above.
