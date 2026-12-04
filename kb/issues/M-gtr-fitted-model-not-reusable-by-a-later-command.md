# A fitted model is not reusable by a later command

`--output-model` writes the substitution model of each partition, but no command reads a model document. A pipeline therefore cannot fit a model once and give it, with its rate, to a later command.

## What is in place

- **Model document**: `--output-model` writes `struct ModelOutput` ([packages/treetime/src/gtr/get_gtr.rs#L41](../../packages/treetime/src/gtr/get_gtr.rs#L41)): W, π, `mu` and the gamma categories of each partition. Only the app backend parses it, to display results. [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) proposes `--model-file` and is not approved
- **Unit of `mu`**: `ancestral` and `homoplasy` estimate the `mu` of each partition on their input branch lengths, so they write `mu` per unit of the input branch length: about 1 on a divergence tree, a rate per year on a time tree in years ([kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy)). `optimize` and `timetree` with one partition write `mu = 1.0` for an inferred model, because their branch lengths carry the scale. The clock rate of `timetree` lives in a separate document (`timetree.clock-model.json`, `clock_rate`), so the substitution model and the time scale are never in one place
- **Model input**: a named model with `--model-params` is the only way to give a model to a command; `--model infer --model-params mu=...` is an argument error ("`--model-params` needs a named `--model`")

A fitted W is not reusable across partition schemes without care: a fitted W depends on the partition scheme, because the dwell-time term weights the pooled substitution counts by the partition rates. For example, the shared W of `--partition-by codon-positions` on `data/dengue/2000` has a C-T to A-G ratio of 3.12.

> [!IMPORTANT]
> **Decision required.** Approve [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) so that `--output-model` of one command feeds `--model-file` of the next, and decide whether the document carries `mu` in substitutions per site, per unit of the input branch length with the unit named, or both. [kb/issues/N-optimize-partition-rate-scale-invariance-tested-for-one-rate-step.md](N-optimize-partition-rate-scale-invariance-tested-for-one-rate-step.md) and the W normalization of [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md) ("A shared W is shared up to its scale") both bear on what the document must store

## Validation

- A model written by `--output-model` and read back reproduces the run that wrote it, bit for bit, on the same tree and alignment

## Related

- [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) - the `--model-file` input that model reuse needs
- [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md) - the rate rules of each command
