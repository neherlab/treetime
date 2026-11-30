# Optimize model document has no log-likelihood or parameter count

`treetime optimize` reports the log-likelihood it maximizes only per iteration: `--output-tracelog` writes one row per evaluation of the loop with the total (`log_lh`), its substitution part summed over all partitions (`log_lh_seq`), its indel part (`log_lh_indel`), and the indel rate (`struct OptimizeTraceRow`, [packages/treetime/src/optimize/trace.rs](../../packages/treetime/src/optimize/trace.rs)), and `--verbosity debug` logs the same values (a line "Iteration N: likelihood ..." per evaluation, `fn log_iteration_likelihood()` in [packages/treetime/src/optimize/run_loop.rs](../../packages/treetime/src/optimize/run_loop.rs)). The model document (`--output-model`) holds W, pi and mu per partition and no likelihood, and no output states the number of free parameters.

The comparison of partition schemes therefore stays impossible from the outputs. `--partition-by codon-positions`, `genes` and `rate-categories` differ in the number of free parameters, and `--shared-params` changes it by 8 per partition for a nucleotide alphabet (5 exchange rates and 3 frequencies). The trace gives one total per iteration, but no AIC, AICc or BIC can be computed without the parameter count, and a scheme comparison also reads the value of each partition. [kb/reports/auto-partitioning.md](../reports/auto-partitioning.md) S6 ("no default criterion has been approved") cannot be settled on data.

With `--gamma-categories` the value to report is the mixture log-likelihood, which already replaces the root log-likelihood everywhere a reconstruction reports one ([kb/decisions/discrete-gamma-rate-variation.md](../decisions/discrete-gamma-rate-variation.md)).

> [!IMPORTANT]
> **Decision required.** What the model document reports for a multi-partition run.
>
> - **Per-partition or total**: the loop maximizes one total over all partitions, but a per-partition breakdown is what a scheme comparison reads. The indel term is part of the objective unless `--no-indels` is set, so a reported value needs its composition named, as the columns of the trace log do
> - **Parameter count**: an information criterion needs the number of free parameters, which depends on the models of the partitions, on `--shared-params`, on `--partition-rates`, on `--gamma-categories`, and on whether the topology moved. Reporting a likelihood without that count invites wrong criteria. Decide whether TreeTime reports the count, reports a criterion itself, or reports neither

## Validation

- The log-likelihood in the model document equals the `log_lh` of the trace row of the returned iteration, checked against a reconstruction run on the returned tree and models
- The reported value of a run with one partition equals the value of the same data without partition settings

## Related

- [M-optimize-loop-stops-on-decreased-likelihood-with-long-branches.md](M-optimize-loop-stops-on-decreased-likelihood-with-long-branches.md) - the trace log shows the size and iteration of the decrease
- [kb/reports/auto-partitioning.md](../reports/auto-partitioning.md) - model selection for partitioned analyses, blocked on this
- [kb/reports/partition-configuration.md](../reports/partition-configuration.md) - the measured scheme comparison, which reports tree lengths only for this reason
