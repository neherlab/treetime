# Interval sets read an empty half-open range as a site

`fn to_interval_set()` converts each half-open range `(start, end)` into the closed interval `(start, end - 1)` with `saturating_sub`, and keeps ranges with `start == end` [`packages/treetime-utils/src/interval/range.rs`](../../packages/treetime-utils/src/interval/range.rs):

- `(0, 0)` becomes `[0, 0]`, so an empty range covers site 0. `range_union()`, `range_difference()`, and `range_intersection()` then count site 0 as gap, missing, or non-character
- `(k, k)` with `k > 0` becomes `[k, k - 1]`, an empty interval. intervallum 1.4.4 asserts against pushing an empty interval (`debug_assert!` in `IntervalSet::push` and `join_or_push`), so debug builds panic and release builds keep an empty interval in the set

`fn from_interval_set()` already drops empty ranges with its `end > start` filter, so only the input direction is affected. Callers pass gap, missing, and non-character range lists: `packages/treetime-graph/src/scope.rs`, `packages/treetime/src/build/fitch_partition.rs`, `packages/treetime/src/seq/indel.rs`, `packages/treetime/src/optimize/topology/new_node_obs.rs`.

> [!IMPORTANT]
> **Investigation required.** No probe has shown that a reader produces an empty range, so the trigger rate is unknown. Collect: a run of the four callers on the bundled datasets with an assertion on `start < end`.

## Fix direction

Drop ranges with `start >= end` in `to_interval_set()`, the owner of the conversion, and add rows `(0, 0)` and `(5, 5)` to the interval tests.
