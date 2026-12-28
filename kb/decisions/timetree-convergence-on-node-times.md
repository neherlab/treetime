# Timetree convergence is judged on node-time movement

The timetree refinement loop converges when the maximum node-time change is less than
`NODE_TIME_TOLERANCE_YEARS = 1e-2` during a round, no polytomy was resolved, and no node gained or
lost a date.

**Type**: New v1 criterion. v0's timetree loop stops early when `ndiff == 0 and n_resolved == 0 and Tc != "skyline"` (see [treetime.py](../../packages/legacy/treetime/treetime/treetime.py#L374)).

**v1 location**:
[`ConvergenceMetrics::has_converged`](../../packages/treetime/src/timetree/convergence/metrics.rs),
measured in [`refinement_round`](../../packages/treetime/src/timetree/round.rs) via
[`convergence/node_times.rs`](../../packages/treetime/src/timetree/convergence/node_times.rs).

## Why `n_diff` cannot see the loop

`n_diff` counts positions where the maximum-likelihood ancestral state differs between rounds. That
state rarely flips even when every node time shifts. Measured on `data/ebola/20` after clock-
constrained propagation was in place: node dates moved by up to 0.023 y in round 1 and 0.065 y in
round 2, and `n_diff` was 0 in every round. Under the old criterion the loop stopped after round 1
on all three configurations tested while the tree was still visibly moving.

The criterion is therefore node-time movement, with `n_diff` retained only as the fallback for a
tree where no node is dated on both sides of the round and no movement is measurable. `n_resolved
== 0` remains required: a round that changed the topology is not converged whatever the times did.

## What is measured

Times are snapshotted at the top of `refinement_round` and compared after `refresh_times`, so
the quantity is the movement *within* a round rather than a difference between rounds. This is
well-defined from round 1 and needs no seeding. Nodes present in only one snapshot are skipped;
polytomy resolution introduces nodes with no earlier position, and such a round is excluded by
`n_resolved` anyway.

A node that has a date in one snapshot and none in the other has no time change to measure, but
its dating moved without bound. `n_date_presence_changes` counts such nodes, the tracelog writes it
as its own column, and a round with a nonzero count is not converged. The time changes stay the
changes of the nodes dated in both snapshots, so `max_time_change` and `rms_time_change` stay
finite.

Both `max_time_change` and `rms_time_change` are recorded and written to the tracelog CSV. Their
ratio is diagnostic: `max` far above `rms` means one node is oscillating while the rest of the tree
is still, i.e. local bistability rather than a loop that failed to settle. A ratio of
$\sqrt{n_{\text{nodes}}}$ is exactly one node moving.

## The tolerance

`1e-2` years is about 3.7 days. It is set at the resolution the data carry, not the resolution the
solver can report:

- sampling dates are rarely recorded finer than a day;
- the biological replication cycle is itself a few days, so movement below that is not
  interpretable;
- node times were quantized by the 300-point branch-length grid when this tolerance was set: movements came out as integer
  multiples of a per-dataset step, about 0.0026 y on `data/ebola/20` and about 0.016 y on
  `data/mpox/clade-ii/1000`. In a run on mpox without that quantization (`tree_opt.nwk`,
  `--clock-rate 5.7e-5 --keep-root --keep-polytomies --no-indels --max-iter 10`) the per-round
  `max_time_change` is 2.76, 1.73, 0.40, 0.115, 0.076, 0.029, 0.033, 0.0093, and the run converges in round 8.

## Results

`data/ebola/20`, no coalescent, converging in 3 rounds where the old criterion stopped after 1:

```
Iteration 1: max_dt=0.0229, rms_dt=0.0046, n_diff=0, n_resolved=0
Iteration 2: max_dt=0.0652, rms_dt=0.0329, n_diff=0, n_resolved=0
Iteration 3: max_dt=0.0064, rms_dt=0.0018, n_diff=0, n_resolved=0  [converged]
```

## Related

- [timetree-clock-constrained-profile-propagation.md](timetree-clock-constrained-profile-propagation.md)
  — without it there is no movement to measure
- [N-timetree-convergence-metric-deficiencies.md](../issues/N-timetree-convergence-metric-deficiencies.md)
  — the remaining defects in the metric set
