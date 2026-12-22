# Timetree indel rate recomputed per refinement iteration

## Summary

With marginal branch lengths and indels enabled, every call to `run_timetree` re-estimates the per-alignment indel rates.

## Details

With marginal branch lengths, `fn run_timetree()` reaches `fn compute_branch_distributions_marginal_mode()`, which calls `IndelPolicy::edge_indels(graph, partitions, branch_lengths)` ([packages/treetime/src/timetree/inference/runner.rs#L411](../../packages/treetime/src/timetree/inference/runner.rs#L411)). With `IndelPolicy::Include`, `edge_indels()` calls the private `fn estimate_indel_rate()` once per alignment: total indels divided by total branch length over edges carrying that alignment, or zero for a zero total ([packages/treetime/src/optimize/indel.rs#L26-L54](../../packages/treetime/src/optimize/indel.rs#L26-L54), [packages/treetime/src/optimize/indel.rs#L203-L229](../../packages/treetime/src/optimize/indel.rs#L203-L229)).

The callers of `run_timetree` are:

- `fn initialize()` ([packages/treetime/src/timetree/init.rs#L74-L78](../../packages/treetime/src/timetree/init.rs#L74-L78))
- every refinement round, through `fn refresh_times()` and `fn infer_times()` ([packages/treetime/src/timetree/round.rs#L262](../../packages/treetime/src/timetree/round.rs#L262))
- `fn infer_final_times()` ([packages/treetime/src/timetree/round.rs#L85](../../packages/treetime/src/timetree/round.rs#L85))
- the confidence reruns of `fn compute_rate_susceptibility()` ([packages/treetime/src/timetree/confidence.rs#L51](../../packages/treetime/src/timetree/confidence.rs#L51))

The estimator reads `branch_lengths`, not the `clock_branch_lengths` updated each round (`packages/treetime/src/timetree/round.rs#L368-L379`). The rates can change when the reconstructed indel counts change or polytomy resolution changes the tree.

The optimize command estimates the rates once before its loop ([packages/treetime/src/optimize/run_loop.rs#L50](../../packages/treetime/src/optimize/run_loop.rs#L50)); `EdgeIndels::recount()` then refreshes the counts and keeps the rates ([packages/treetime/src/optimize/indel.rs#L68-L81](../../packages/treetime/src/optimize/indel.rs#L68-L81)). The timetree runner has no such split.

## Impact

> [!IMPORTANT]
> **Investigation required.** Trace rates, counts and total branch lengths per round on indel-rich alignments. Check whether rates oscillate and whether this affects convergence or branch lengths.

## Fix

> [!IMPORTANT]
> **Decision required.** Keep re-estimation when counts change or estimate the indel rates once before the timetree refinement loop, matching the optimize command, and pass the `EdgeIndels` into the time inference. Hold the rates fixed across iterations and recount the indels with `EdgeIndels::recount()` when the reconstruction changes.
