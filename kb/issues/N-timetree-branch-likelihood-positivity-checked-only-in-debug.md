# Branch length likelihood checks branch rate positivity only in debug builds

`fn compute_branch_length_distribution()` takes one `branch_rate`, the clock rate times the edge's gamma, and asserts its precondition with `debug_assert!(branch_rate > 0.0, ...)` [packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L27](../../packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L27). Release builds strip the check. `fn branch_length_grid_to_time_range()` divides the branch-length grid by `branch_rate` [packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L309-L314](../../packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L309-L314), so a zero, negative, or NaN value produces an infinite, reversed, or NaN time range before the grid is built. `GridFn::from_range_values()` passes that range to [packages/treetime-grid/src/grid.rs#L38-L46](../../packages/treetime-grid/src/grid.rs#L38-L46), which rejects non-finite or unordered endpoints in all builds.

The production caller, `fn compute_branch_distributions_marginal_mode()`, passes `clock_rate * gamma` (`packages/treetime/src/timetree/inference/runner.rs`). The producers have these checks:

- **Estimated rate**: when the root-to-tip regression gives a non-positive rate, `timetree` takes the rate of the Gaussian timetree instead (`fn clock_fit_or_gaussian_rate()` in `packages/treetime/src/timetree/init.rs`, with `fn ClockFitResult::into_clock_fit_or()` in `packages/treetime/src/clock/clock_regression.rs`, since f6ca696c1), and stops with an error when that rate is undefined (`fn GaussianTree::rate()` in `packages/treetime/src/clock/gaussian.rs`); the pre-loop refits on a `least-squares` root stop on a non-positive rate instead (`fn ClockModel::from_regression()`, [kb/decisions/timetree-runs-no-time-inference-on-a-non-positive-clock-rate.md](../decisions/timetree-runs-no-time-inference-on-a-non-positive-clock-rate.md)). `fn ClockModel::from_regression_allow_negative()` keeps a non-positive rate only for the `clock` command; `--allow-negative-rate` of `timetree` only lets the root search accept roots with a negative rate
- **Fixed rate**: `fn ClockModel::with_fixed_rate()` rejects a non-positive `--clock-rate` and the non-positive fallback rate (`packages/treetime/src/clock/clock_model.rs`)
- **Marginal clock-rate step**: requires a positive, finite reference rate and multiplies it by an exponential factor (`fn step_marginal_clock_rate()` in `packages/treetime/src/timetree/optimization/marginal_clock_rate.rs`)
- **Gammas**: `fn unit_gammas()` sets every gamma to `1.0`, and `fn apply_relaxed_clock()` floors gamma at `0.1` or falls back to `1.0` (`packages/treetime/src/timetree/optimization/relaxed_clock.rs`)
- **Rate susceptibility of the confidence intervals**: the lower rate is at least 0.1 times the current rate (`fn compute_rate_susceptibility()` in `packages/treetime/src/timetree/confidence.rs`)

## Impact

- A zero, negative or NaN branch rate trips an assertion in debug builds. Release builds report invalid grid endpoints without naming the branch rate.

## Fix

Replace the `debug_assert!` with a check that runs in all builds and returns a contextual error. `compute_branch_length_distribution()` already returns `Result`, so the error propagates without an API change.

## Validation

- Unit tests for zero, negative, and NaN `branch_rate` that expect an error in both debug and release builds

## Related issues

- [N-error-suppression-unwrap-or-defaults.md](N-error-suppression-unwrap-or-defaults.md): other `debug_assert!` checks that release builds strip
- [N-numerical-stability-magic-constants.md](N-numerical-stability-magic-constants.md)
