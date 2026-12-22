# A test helper builds lineage expectations with non-positive counts

`fn constraint_expectation()` [packages/treetime/src/test_utils/timetree.rs#L48-L64](../../packages/treetime/src/test_utils/timetree.rs#L48-L64) builds the `LineageExpectation` of a tree from its date constraints: only the nodes with a given time get a posterior time, and internal nodes without a date keep the default `NodePosterior`. In `packages/treetime/src/coalescent/mean_field.rs#L343-L354`, each undated internal node contributes `1 - child_count` at every time. For a binary tree with three tips and only tip dates, the two internal nodes contribute -2. After two of the tips have been sampled, one tip contributes +1, giving a count of -1. The fixtures in `packages/treetime/src/timetree/__tests__/test_coalescent_timescale.rs#L175-L188` and `fn setup_graph()` in `packages/treetime/src/coalescent/__tests__/helpers.rs` give dates to the internal nodes too.

> [!IMPORTANT]
> **Investigation required.** Locate the reported internal error at Tc = 0.1 and 1.0 on a tree with only leaf dates. `CoalescentPrior::new()` checks the time scale, not the sign of the counts (`packages/treetime/src/coalescent/mean_field.rs#L42-L100`). Check whether a production path can leave internal nodes undated.

## Fix direction

Build the helper's expectation from a complete set of node times (for example the Gaussian timetree of the constraints), so it matches what the pipeline passes to `LineageExpectation`.

## Validation

Check the counts against a hand count on a three-tip tree with only leaf dates. `CoalescentPrior::new()` on the helper's expectation succeeds for $T_c \in \{0.1, 1, 10\}$ on the trees of the tests above.
