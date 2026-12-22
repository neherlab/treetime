# Error suppression via defaults and silent fallbacks

Several locations substitute a default value for data that carries meaning, or continue silently where the data is inconsistent. None of them is known to change an output today, but each one hides the cause when an upstream defect occurs.

## Defaults on data that carries meaning

- [packages/treetime/src/optimize/topology/merge_shared_mutations.rs#L388](../../packages/treetime/src/optimize/topology/merge_shared_mutations.rs#L388): substitutions default to an empty slice (`map_or(empty_subs, ..)`) when the edge has no observation. An edge without an observation has no mutations, so this default is plausibly correct; a type that cannot be absent would make that explicit
- [packages/treetime/src/timetree/optimization/relaxed_clock.rs#L33](../../packages/treetime/src/timetree/optimization/relaxed_clock.rs#L33): a missing branch length becomes 0.0. The denominator is `opt_len + one_mutation`, so no division by zero follows, but the edge silently enters the relaxed-clock fit as a zero-length branch
- [packages/treetime/src/timetree/optimization/relaxed_clock.rs#L63](../../packages/treetime/src/timetree/optimization/relaxed_clock.rs#L63): missing coefficients default to zero, and a missing `gamma` of the parent defaults to 1.0 a few lines below. The postorder and preorder passes visit every node, so neither default is reached

## `branch_lengths[&edge_key].unwrap_or(one_mutation)` fallback

[packages/treetime/src/timetree/inference/runner.rs#L429](../../packages/treetime/src/timetree/inference/runner.rs#L429): an edge without a branch length gets `one_mutation` (1 / total sites) as the current length for the marginal branch likelihood grid. A missing branch length can indicate a tree-loading error or an uninitialized edge, but the fallback silently assigns a plausible value. `fn timetree_branch_lengths()` [packages/treetime/src/timetree/inference/runner.rs#L510](../../packages/treetime/src/timetree/inference/runner.rs#L510) uses 0.0 only if both the clock length and the input length are absent.

## `Composition::adjust_count` clamps negative counts

[packages/treetime/src/seq/composition.rs#L62](../../packages/treetime/src/seq/composition.rs#L62) uses `saturating_add_signed`, which silently clamps a count to 0 on underflow. A negative composition count indicates a data integrity problem that should be reported, not masked.

## Fix

Replace each default with an explicit error that names the node or edge, or with a type that makes the missing case impossible, unless the default is provably correct (then state the invariant in the type).

## Related issues

- [N-seq-substitution-chain-checked-only-in-debug-builds.md](N-seq-substitution-chain-checked-only-in-debug-builds.md)
- [N-gtr-inference-non-convergence-not-reported-to-callers.md](N-gtr-inference-non-convergence-not-reported-to-callers.md)
- [N-partition-missing-node-state-yields-empty-sequence.md](N-partition-missing-node-state-yields-empty-sequence.md)
