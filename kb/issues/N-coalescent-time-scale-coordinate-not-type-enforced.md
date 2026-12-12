# The coalescent time scale does not enforce calendar coordinates

> [!IMPORTANT]
> **Decision required.** Keep the calendar-year convention on `PiecewiseConstantFn` or enforce it when constructing the coalescent time scale. Both consumers take a schedule with numeric breakpoints that carry no coordinate type.

`fn CoalescentPrior::new()` [packages/treetime/src/coalescent/mean_field.rs#L42](../../packages/treetime/src/coalescent/mean_field.rs#L42) and `fn LineageExpectation::merger_rate_schedule()` [packages/treetime/src/coalescent/mean_field.rs#L461](../../packages/treetime/src/coalescent/mean_field.rs#L461) evaluate $T_c$ on the calendar grid of the lineage expectation. A constant is independent of the coordinate. A varying schedule needs breakpoints in numeric dates. A caller can supply times before present instead.

## Options

- Keep the generic schedule and document the coordinate at each boundary
- Restrict construction to constants and calendar-domain fits. The existing `struct CoalescentTimescale` [packages/treetime/src/timetree/coalescent_timescale.rs#L137-L140](../../packages/treetime/src/timetree/coalescent_timescale.rs#L137-L140) pairs a schedule with an optional report. Passing the wrapper alone would still allow construction from arbitrary breakpoints

## Validation

Check a constant at several dates and a fitted schedule on both sides of a calendar breakpoint. Compare with the fitted segment values. Check serialization separately if the output schema changes.

See [kb/algo/coalescent-contribution-refactor.md](../algo/coalescent-contribution-refactor.md).
