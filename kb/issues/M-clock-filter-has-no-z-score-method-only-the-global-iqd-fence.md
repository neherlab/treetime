# The clock filter has only the global IQD fence, with no z-score method

v0 selects between two clock-filter methods with `--clock-filter-method`: `residual`, the global IQD fence on the
root-to-tip residual, and `local`, a z-score against a time predicted from the tip's tree neighborhood. v1 ports
`residual` only, and the v0 compatibility layer rejects `--clock-filter-method`
([packages/app-cli/src/cli/v0_args.rs#L119](../../packages/app-cli/src/cli/v0_args.rs#L119)). A user who filtered with
`--clock-filter-method=local` in v0 has no counterpart in v1 and gets a different flagged set.

The gap matters beyond parity because the ported rule has no per-tip scale. The deviation is the raw residual
`date * rate + intercept - div` (`fn clock_deviation()`
[packages/treetime/src/clock/clock_model.rs#L183](../../packages/treetime/src/clock/clock_model.rs#L183)) and the IQD
of all residuals is the only normalizer, so a tip whose placement the tree constrains weakly is judged on the same
absolute scale as one in a dense, well-dated clade. The filter also runs once, against the post-reroot fit and before
the rate is final (`run_pre_loop()`
[packages/treetime/src/timetree/pre_loop.rs#L46](../../packages/treetime/src/timetree/pre_loop.rs#L46)).

## v0

- `local_filter()` [packages/legacy/treetime/treetime/clock_filter_methods.py#L43](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L43),
  with `calculate_node_timings()`, `collect_node_info()` and `flag_outliers()` in the same file
- Its `z_scale` is one number for the whole tree, `np.std(dev)` over the exact-date tips
  ([clock_filter_methods.py#L156](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L156)), so v0's
  improvement over `residual` is the predictor, not the scale
- Selected by `--clock-filter-method`, which reuses the `--clock-filter` number as a z threshold instead of an IQD
  multiple ([packages/legacy/treetime/treetime/treetime.py#L457](../../packages/legacy/treetime/treetime/treetime.py#L457))
- Each outlier is labelled `date_too_early`, `date_too_late` or `excess_mutations`
  ([clock_filter_methods.py#L74-L85](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L74-L85))

## v1

- The only rule: `fn clock_filter()` [packages/treetime/src/clock/clock_filter.rs#L20](../../packages/treetime/src/clock/clock_filter.rs#L20),
  documented in [kb/algo/clock.md](../algo/clock.md), "IQD Outlier Detection"
- Already listed as not ported: [kb/features/clock.md#L49](../features/clock.md#L49),
  [kb/algo/unimplemented.md#L36](../algo/unimplemented.md#L36)

## Fix direction

[kb/proposals/clock-filter-z-score-from-the-gaussian-timetree.md](../proposals/clock-filter-z-score-from-the-gaussian-timetree.md)
proposes taking the predicted tip time from the Gaussian timetree rather than from a ported copy of v0's ad-hoc pass,
and gives each tip the model variance of its own prediction, which neither v0 method has. The reading there is that
`GaussianTree` already computes the leave-one-out predictive distribution of every leaf and discards it in
`GaussianTree::clock()` ([packages/treetime/src/clock/gaussian.rs#L111-L139](../../packages/treetime/src/clock/gaussian.rs#L111-L139)),
so the numerical work is a removed filter rather than a new pass.

> [!IMPORTANT]
> **Investigation required.** The claim that the leaf totals of the Gaussian forward pass are leave-one-out predictives
> is a code reading, not a measurement, and the whole fix direction rests on it. Verify it on a hand-made tree before
> building anything; the proposal states the oracle and the matched-`eta` caveat.

> [!IMPORTANT]
> **Decision required.** Four open choices, stated with their options and evidence in the proposal's decision block:
> the CLI surface (v0's `--clock-filter-method`, a separate `--clock-filter-z`, or replacing the IQD rule); whether the
> two rules compose by union, by intersection, or exclusively; whether the z's are rescaled by a robust dispersion
> estimate, which would let `clock` run without a sequence length, or left uncalibrated with a new `--sequence-length`
> flag for `clock`; and whether the filter iterates to a fixed point or keeps the single pass. A divergence from v0's
> `local` method — the per-tip scale is one — needs a file in `kb/decisions/`.

## Validation

- The two rules' flagged sets, measured at matched counts on `data/sc2/4500`, `data/ebola/362`,
  `data/mpox/clade-ii/1000` and `data/flu/h3n2/200`, before any surface is chosen: if they agree, one rule is enough
- A deliberately mis-dated tip in a dense clade is flagged where the IQD rule does not; a correctly dated tip on a long
  isolated branch is not flagged where the IQD rule flags it
- The IQD path's flagged sets on those datasets are unchanged with the new rule off
