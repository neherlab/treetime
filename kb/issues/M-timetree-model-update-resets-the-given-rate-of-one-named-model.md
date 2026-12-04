# The timetree model update sets the given rate of a single named model to 1

A `timetree` run with one partition and a named model with a given rate, for example `--model jc69 --model-params mu=2`, keeps μ = 2 through the passes before the refinement rounds: a run with one partition has no rate step and no normalization there ([kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md#relative-rates), "Rates after the first fit"). The divergence lengths and the start clock rate are therefore in the scale of μ = 2. The model update of the first refinement round then divides μ by its site-weighted mean, which for one partition is μ itself, so μ becomes 1 ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)). The clock rate and the divergence lengths keep the old scale.

The mechanism, from the code:

- `fn update_partition_models()` ([packages/treetime/src/optimize/partition_models.rs](../../packages/treetime/src/optimize/partition_models.rs)) calls `fn normalize_partition_rates()` in every update, for every number of partitions and every `--partition-rates` value
- `fn scale_rates_to_unit_mean()` ([packages/treetime/src/optimize/partition_rates.rs](../../packages/treetime/src/optimize/partition_rates.rs)) divides every μ by the site-weighted mean when the mean is not 0, also for one partition
- The clock regression of the rounds (`fn update_clock_model()`, [packages/treetime/src/timetree/round.rs](../../packages/treetime/src/timetree/round.rs)) reads the divergence lengths, which stay in the scale of μ = 2, while the time inference reads the likelihood of the model with μ = 1

Without a coalescent prior, the clock rate then stays in the old scale while the model expects half the substitutions per unit of branch length. The segment-tree loop runs the same model update. A run with one `infer` partition has μ = 1 before the rounds and is not affected; runs with several partitions start the rounds with a site-weighted mean of 1 (normalized with `--partition-rates estimate`, every μ 1 with `equal`), so their normalization factor stays 1 in the first update.

> [!IMPORTANT]
> **Investigation required.** The effect on the dates and the clock rate is not measured. Run `timetree` on `data/flu/h3n2/20` with `--model jc69 --model-params mu=2` and with `--model jc69` and compare the clock rate, the root date and the node dates. With a correct scale, the two runs give the same dates and clock rates that differ by the factor 2.

## Fix direction

Normalize the rates only where the passes before the rounds normalize them: with two or more partitions and estimated rates (`PartitionRates::estimates()`). With one partition, the clock-rate step is the only rate step, so μ keeps its value.

## Validation

- A test in `packages/treetime/src/optimize/__tests__/test_update_partition_models.rs`: one partition with a named model and μ = 2 keeps μ = 2 bit-equal after the model update (seed fault: the unconditional normalization)
- The measurement above, before and after the fix
