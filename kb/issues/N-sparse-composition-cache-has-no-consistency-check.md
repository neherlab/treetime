# The sparse composition cache has no consistency check

Each node observation carries a `Composition`, the character counts of the sequence the node would replay. It is maintained incrementally: `fn add_sub()`, `fn add_indel()` and `fn adjust_count()` update it in the Fitch forward pass, in the native builder's Fitch partition, in `fn rewritten_obs()` of regraft and in `fn hoist_reversions()`, while rerooting and `fn insert_new_node_obs()` recompute it from a rebuilt sequence. `fn adjust_count()` saturates at zero ([packages/treetime/src/seq/composition.rs](../../packages/treetime/src/seq/composition.rs)), so an accounting error loses itself instead of surfacing. Every new topology edit has to update the counts correctly, and nothing checks that they still match the sequence they describe.

This is the one item of the removed `N-fitch-sparse-representation-cleanups` issue that the cleanup did not close.

## What exists

`fn fitch_node_sequences()` ([packages/treetime/src/test_utils/sparse_expansion.rs](../../packages/treetime/src/test_utils/sparse_expansion.rs)) compares the stored composition of every node with `Composition::with_seq()` of its replayed, unknown-marked sequence. That covers freshly built reconstructions in the tests that call it. It does not cover the states that topology edits leave behind, which is where an incremental update can go wrong.

## Why the obvious extension does not work yet

Asserting the same invariant for every node at the start of `fn SparseBackwardPass::node()` ([packages/treetime/src/partition/marginal/sparse/backward.rs](../../packages/treetime/src/partition/marginal/sparse/backward.rs)) fails 9 tests, identically on `4215965b8` and on the cleanup working tree:

- `optimize::__tests__::test_no_indels::tests::test_no_indels_drops_indel_contribution_from_likelihood`
- `optimize::__tests__::test_no_indels::tests::test_no_indels_optimizer_ignores_indel_counts`
- `optimize::__tests__::test_optimize_indel::tests::test_optimize_indel_min_branch_length_clamping` (both cases)
- `optimize::__tests__::test_optimize_indel::tests::test_optimize_indel_zero_bl_pipeline_escapes_zero` (both cases)
- `optimize::__tests__::test_run_optimize_loop::tests::test_run_optimize_loop_improves_likelihood`
- `optimize::__tests__::test_run_optimize_loop::tests::test_run_optimize_loop_records_joint_likelihood_with_sparse_indels`
- `optimize::topology::__tests__::test_split_alignment_topology::tests::test_reversion_hoist_of_a_codon_split_alignment_tests_interaction_on_alignment_positions::case_1_deletions_adjacent_only_in_a_partition`

Every one of these assigns an indel straight into the edge observations, as `obs_edges[key].indels = vec![deletion((0, 3), "ACG")]`, to exercise the Poisson indel term, and never updates the compositions of the nodes below. The replayed sequence then carries three gaps where the stored composition still counts one `A`, one `C` and one `G`: on the 16-site fixture alignment, node 0 holds `A:4 C:4 G:4 T:4` while its replay gives `-:3 A:3 C:3 G:3 T:4`.

The failures are therefore artifacts of fixtures that build an inconsistent state on purpose. They neither confirm nor refute a defect in the production paths; they show that the validation the removed issue proposed cannot be switched on as written.

> [!IMPORTANT]
> **Investigation required.** Whether any topology edit leaves a stale composition behind is unknown. The evidence above comes only from fixtures that construct the inconsistency deliberately. Establish the question with the check enabled over consistent fixtures before changing any production code.

## Fix direction

Give the fixtures a helper that applies an indel to an edge and to the compositions of the nodes below it, so that a test that wants an indel gets a consistent partition; then enable the comparison over all nodes in debug builds, and exercise it over the topology operations that maintain the counts incrementally: collapse, reversion hoisting, sibling merging, rerooting and `fn insert_new_node_obs()`.

## Locations

- `fn adjust_count()`, `fn add_sub()`, `fn add_indel()`: [packages/treetime/src/seq/composition.rs](../../packages/treetime/src/seq/composition.rs)
- Fitch forward pass: [packages/treetime/src/partition/fitch/passes.rs](../../packages/treetime/src/partition/fitch/passes.rs); native builder: [packages/treetime/src/build/fitch_partition.rs](../../packages/treetime/src/build/fitch_partition.rs)
- Topology edits: [packages/treetime/src/optimize/topology/hoist_reversions.rs](../../packages/treetime/src/optimize/topology/hoist_reversions.rs), [packages/treetime/src/optimize/topology/new_node_obs.rs](../../packages/treetime/src/optimize/topology/new_node_obs.rs), [packages/treetime/src/optimize/topology/regraft.rs](../../packages/treetime/src/optimize/topology/regraft.rs)
- Rerooting: [packages/treetime/src/partition/marginal/sparse/reroot.rs](../../packages/treetime/src/partition/marginal/sparse/reroot.rs)
