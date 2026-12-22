# Min-dev rerooting lacks oracles for endpoint roots and ties

## Background

The intended `min-dev` objective minimizes root-to-tip distance variance. `RerootMethod::MinDev` runs the edge search at `RootObjective::FixedRate(0.0)`, exact on every edge, through the date-free entry `fn reroot_date_free()` in `clock`, `timetree` and `optimize` ([kb/algo/reroot.md](../algo/reroot.md)). Analytic fixtures cover interior optima: a cherry roots at equal distances and the star $(A{:}1, B{:}2, C{:}6)$ roots $9/4$ up the branch to $C$ ([`packages/treetime/src/reroot/__tests__/test_date_free.rs`](../../packages/treetime/src/reroot/__tests__/test_date_free.rs)); the `min-dev` root is independent of the date values ([`packages/treetime/src/reroot/__tests__/test_driver.rs`](../../packages/treetime/src/reroot/__tests__/test_driver.rs)).

Min-dev has a near-endpoint test (`test_date_free_min_dev_keeps_the_root_when_the_optimum_is_within_the_edge_end_band`). Optima beyond a tip are tested at a fixed nonzero rate: `test_reroot_past_a_tip_roots_at_a_new_node_with_a_zero_length_branch_to_the_tip` and `test_reroot_past_a_tip_without_edge_split_keeps_the_parent_end` root a tree whose optimum lies past a tip, through the helpers `setup_tip_past_optimum_graph()` and `reroot_at_fixed_rate()` ([`packages/treetime/src/reroot/__tests__/test_driver.rs#L288-L326`](../../packages/treetime/src/reroot/__tests__/test_driver.rs#L288-L326)). These tests can serve as a template for the min-dev endpoint fixtures. No test pins a tie between edges.

TreeTime v0 cannot serve as the correctness oracle for this objective. Although v0 passes `slope=0` and documents minimum-variance behavior, its candidate score retains the estimated-rate regression term. See [kb/v0-errata/clock-min-dev-fixed-slope-score.md](../v0-errata/clock-min-dev-fixed-slope-score.md).

## Impact

Negligible. Interior optima are tested analytically for min-dev, and endpoint handling is tested at a fixed nonzero rate; the residual risk lies in min-dev endpoint handling (an optimum at an existing node, clamped splits) and in ties between edges.

## Required oracle

- Fixtures whose minimum-variance root lies on an existing node, with the expected node derived analytically
- Fixtures with tied optima on several edges, with an explicit deterministic expectation
- Any v0 comparison is labeled as regression coverage for [kb/v0-errata/clock-min-dev-fixed-slope-score.md](../v0-errata/clock-min-dev-fixed-slope-score.md), not as a correctness oracle

## Proposed implementation plan

1. **Endpoint fixture.** In `packages/treetime/src/reroot/__tests__/test_date_free.rs`, add a tree whose minimum-variance root lies on an existing internal node (for example the tree `(A:0.5,(B:1,C:1)N:0.5)R;` whose distances from N are all 1); run `fn reroot_date_free()` with `RerootMethod::MinDev`, with and without edge split, and compare the whole rooted graph (clades and branch lengths). Oracle: the variance of the root-to-tip distances as a function of the root position, minimized by hand
2. **Tie fixture.** A symmetric tree with equal optima on two edges; assert the root that the deterministic tie rule of the edge search selects, and state that rule in the test name. If the edge search has no deterministic tie rule, stop and report it as a defect
3. **Helpers.** Reuse `setup_tip_past_optimum_graph()` and `reroot_at_fixed_rate()` of `test_driver.rs` (lines 384 and 393) as the pattern, at `RootObjective::FixedRate(0.0)`
4. **Validate.** `just lint-rs`, `just test-rs`; check that a fault in endpoint placement makes the fixture fail
