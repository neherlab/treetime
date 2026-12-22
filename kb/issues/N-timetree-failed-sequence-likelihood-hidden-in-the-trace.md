# A failed sequence likelihood looks the same as an absent one in the timetree trace

`fn compute_sequence_log_lh()` [packages/treetime/src/timetree/convergence/likelihood.rs#L6-L17](../../packages/treetime/src/timetree/convergence/likelihood.rs#L6-L17) returns `None` in two different situations: the branch model is not `BranchModel::Marginal`, so no sequence likelihood exists, and `fn PartitionSet::graph_log_lh()` [packages/treetime/src/partition/set.rs#L144-L146](../../packages/treetime/src/partition/set.rs#L144-L146) returned an error, which the function logs at `debug!` level and then discards.

Both cases reach the reader as the same value: the `log_lh_seq` cell of the iteration record is empty [packages/treetime/src/timetree/convergence/metrics.rs#L20](../../packages/treetime/src/timetree/convergence/metrics.rs#L20), and the run log prints `log_lh_seq=NaN` [packages/treetime/src/timetree/convergence/optimizer.rs#L89](../../packages/treetime/src/timetree/convergence/optimizer.rs#L89). At the default log level the error message does not appear, so a reader of the trace cannot tell a model without a sequence likelihood from a failed evaluation.

> [!IMPORTANT]
> **Investigation required.** No input is known that makes `graph_log_lh` fail during the timetree loop. The fallible step in `root_log_lh` is `GraphSchedule::new` ([packages/treetime/src/partition/marginal/shared/update.rs#L68](../../packages/treetime/src/partition/marginal/shared/update.rs#L68)). Check whether an invalid graph can reach this step after the marginal passes have already used the schedule.

## Fix direction

> [!IMPORTANT]
> **Decision required.** If a failure can reach the trace, separate the two cases. Options: return `Result<Option<LogLh>, Report>` from `compute_sequence_log_lh` and let `fn TimetreeOptimizer::record()` [packages/treetime/src/timetree/convergence/optimizer.rs#L50-L97](../../packages/treetime/src/timetree/convergence/optimizer.rs#L50-L97) propagate the error, which stops the run with the cause; or keep the soft failure and distinguish the two cases in the trace, so that a reader sees which iterations failed.

## Related

- [N-timetree-convergence-metric-deficiencies.md](N-timetree-convergence-metric-deficiencies.md) - the likelihood columns of the same trace play no part in the convergence decision
