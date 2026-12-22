# The model update can take most of the time of a timetree round

The model update of each `timetree` round ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)) runs a marginal update in marginal mode. It counts expected transitions and fits GTR for inferred models, and fits relative rates when estimated (`packages/treetime/src/optimize/partition_models.rs#L27-L33`). On dengue with codon partitions it took most of the round time.

## Evidence

`treetime timetree --branch-length-mode marginal --max-iter 10 --seed 42` before and after the model update was added, both runs at the same time on one host. The time of the update runs from its log line "Updating the substitution models" to the start of the time inference of the round.

| Dataset                                                     | s/round before | s/round after | Model update s/round | CPU time of the run, after/before |
| ----------------------------------------------------------- | -------------- | ------------- | -------------------- | --------------------------------- |
| `data/flu/h3n2/200`                                         | 0.09           | 0.11          | 0.01                 | 1.0                               |
| `data/ebola/362`                                            | 0.18           | 0.56          | 0.38                 | 1.7                               |
| `data/dengue/2000`, codon positions                         | 2.61           | 9.47          | 6.31                 | 2.0                               |

The dengue runs used `--config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partitions codon-positions`.

### Steps of the update

Timestamps of each step in rounds 1 to 3 of the dengue run on a quiet host, before the constrained rate fit. The round took 5.6 s:

| Step | Time per round | Location |
| --- | --- | --- |
| Expected transition counts | 1.2 s | `PartitionSet::transition_counts()` |
| W and π fit | below 1 ms | `fn infer_gtr_group()` |
| Rate step | 2.3 s, 16 to 29 likelihood evaluations per partition | `fn step_partition_rates()` |
| Marginal update | 0.2 s | `PartitionSet::marginal_update()` |

### Constrained rate fit

The rate step (`fn fit_rates_at_unit_mean()` in `packages/treetime/src/optimize/constrained_rates.rs`) fits the rates at the maximum under a site-weighted mean of 1 with Newton steps on the plane of the constraint. Each step evaluates the log-likelihood of each partition twice for the central differences and at least once for the line search, and the runs below need 2 to 4 steps per round. The search over a multiplier that the Newton steps replaced ran one rate search per partition for each multiplier, with 4 to 12 multipliers per round.

Model update, from "Updating the substitution models" to the log line of the rate step, both versions at the same time on one loaded host (the multiplier search before, the Newton steps after; `--max-iter 6`). Round 1 has the same input in both versions; later rounds differ, because the version before also fitted the clock rate on the grid peaks of the edges:

| Dataset | Round 1 before, s | Round 1 after, s | Rounds 1 to 6 after, s | Time inference after, s |
| --- | --- | --- | --- | --- |
| `data/flu/h3n2/500/timetree-srd06.yaml` | 21.8 | 0.6 | 0.6 to 1.5 | 0.9 to 1.4 |

On `data/dengue/2000` with codon positions, the update takes 14 to 31 s per round, against 6 to 14 s of time inference (10 rounds).

## Fix

Fewer likelihood evaluations per step: derivatives of each partition's log-likelihood in μ from the edge contributions of one pass instead of two extra passes for central differences, the partitions evaluated in parallel, and a cheaper count of expected transitions.

## Validation

A model update that takes less time than the time inference of its round on the datasets above.
