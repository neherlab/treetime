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

The dengue runs used `--config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partition-by codon-positions`. The gamma run shared a host with load 22 to 40, and its rounds took 80 to 297 s.

> [!IMPORTANT]
> **Investigation required.** Which step of the update costs the time. Profile one round of the dengue run without gamma and give the shares of the expected counts (`PartitionSet::transition_counts()`), the GTR fit, which runs its full 40 iterations there ([M-timetree-round-gtr-fit-does-not-converge-on-dengue-codon-positions.md](M-timetree-round-gtr-fit-does-not-converge-on-dengue-codon-positions.md)), the rate step, and the marginal update.

## Validation

The profile of the dengue round, and a model update that takes less time than the time inference of its round on the datasets above.
