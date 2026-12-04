# Ancestral with an inferred model has no rate input for a time tree

`treetime ancestral` with an inferred model reads the branch lengths of its input tree as expected substitutions per site. With one partition it sets the substitution rate to 1 after the fit, and with several partitions of one alignment it scales the rates to a mean of 1. A time tree carries branch lengths in years, and no setting gives `ancestral` the scale of its input or the rate of an inferred model, so a reconstruction on a time tree treats a branch of 85 years as 85 substitutions per site.

The rule is `InferredRate::for_partition_count()` ([packages/treetime/src/partition/inferred_rate.rs#L11-L13](../../packages/treetime/src/partition/inferred_rate.rs#L11-L13)): one partition gives `InferredRate::Unit`, whose `apply()` calls `gtr.set_mu(1.0)`, and `fn build_alignment_partitions()` ([packages/treetime/src/ancestral/plan.rs#L180](../../packages/treetime/src/ancestral/plan.rs#L180)) applies it to every partition of the run, then calls `scale_rates_to_unit_mean()` for an alignment with several partitions. The rule follows v0 and is recorded under "Rates after the first fit" in [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md).

## What is in place

- `timetree` writes its tree also in substitutions per site (`--output-divergence-tree-nwk`, `--output-divergence-tree-nexus`, default files `timetree.divergence.nwk` and `timetree.divergence.nexus`), and the bundled Nextstrain pipelines pass that tree to `ancestral`, as `augur ancestral` reads the divergence tree of `augur refine`
- `ancestral` warns when the branch lengths imply more than 10 times the substitutions that the reconstruction finds (`fn warn_branch_lengths_beyond_substitutions()`, [packages/treetime/src/ancestral/pipeline.rs](../../packages/treetime/src/ancestral/pipeline.rs)). The expected count is the sum over the partitions of the alignment of mu times their sites, times the tree length. A tree in years exceeds the limit by about the inverse of the clock rate

## Size of the error

Measured on `data/ebola/362` with `treetime pipeline --config data/ebola/362/pipeline-nextstrain.yaml`, when its `ancestral` step read the time tree, against `treetime ancestral` on the input tree of the same run with the same flags:

| Run | Tree total branch length | Reconstructed substitutions |
| --- | --- | --- |
| `ancestral` on the input divergence tree | 0.0542 substitutions per site | 1228 |
| `ancestral` on the time tree | 58.36 years | 3986 |

The time tree gives 3.2 times as many substitutions. On `data/dengue/20` the same comparison gives 4277 against 38621, a factor of 9. The inflation grows with the ratio of the time scale to the divergence scale, so it is largest for slowly evolving genomes and long time spans.

## No way to supply the rate of an inferred model

A named model keeps the `mu` of `--model-params`, and that path gives the right answer on a time tree: `--model hky85 --model-params kappa=4 mu=0.000619` on the `data/dengue/20` time tree reconstructs 4257 substitutions, against 4277 on the divergence tree. The inferred model has no such path:

- `--model infer --model-params mu=...` is an argument error: "`--model-params` needs a named `--model`"
- No command reads a model document. `--output-model` writes `struct ModelOutput` ([packages/treetime/src/gtr/get_gtr.rs#L41](../../packages/treetime/src/gtr/get_gtr.rs#L41)), and only the app backend parses it, to display results. [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) proposes `--model-file` and is not approved
- The `timetree` model document reports `mu = 1.0` for an inferred partition. Its clock rate lives in a separate document (`timetree.clock-model.json`, `clock_rate`), so the substitution model and the time scale are never in one place

A pipeline that fits a model once and reuses it downstream, with `mu` in substitutions per year on a time tree, is therefore not expressible.

> [!IMPORTANT]
> **Decision required.** Two parts need a choice.
>
> - **Scale input**: either let `--model-params mu=...` apply to `--model infer` (the model is fitted, the rate is given), add a `--branch-length-unit years|substitutions` that takes the rate from a clock model, or require the divergence tree and the named-model path and document them
> - **Model reuse**: approve [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) so that `--output-model` of one command feeds `--model-file` of the next, and decide whether the document carries `mu` in substitutions per site, per year, or both with the unit named. [kb/issues/N-optimize-partition-rate-scale-invariance-tested-for-one-rate-step.md](N-optimize-partition-rate-scale-invariance-tested-for-one-rate-step.md) and the W normalization of [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md) ("A shared W is shared up to its scale") both bear on what the document must store

A fitted W is not reusable across partition schemes without care: a fitted W depends on the partition scheme, because the dwell-time term weights the pooled substitution counts by the partition rates. For example, the shared W of `--partition-by codon-positions` on `data/dengue/2000` has a C-T to A-G ratio of 3.12.

## Validation

- `ancestral` on a time tree and on the divergence tree of the same `timetree` run reconstruct the same substitutions, once the scale reaches the model
- A model written by `--output-model` and read back reproduces the run that wrote it, bit for bit, on the same tree and alignment

## Related

- [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) - the `--model-file` input that model reuse needs
- [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md) - the rule that sets mu to 1 after the first fit
