# Marginal branch-length clamping has unresolved numerical policy and ownership

> [!IMPORTANT]
> **Decision required.** The floor matches v0, which raises every marginal branch length to `MIN_BRANCH_LENGTH * one_mutation` with `MIN_BRANCH_LENGTH = 1e-3` [packages/legacy/treetime/treetime/treeanc.py#L752-L760](../../packages/legacy/treetime/treetime/treeanc.py#L752-L760). Keeping the clamp preserves v0 parity. Exact-zero handling ($e^{Q \cdot 0} = I$ through a log-safe path) or rejection of zero-length branches would diverge from v0 and needs approval with parity and numerical validation.

The marginal passes raise every branch below `MIN_BRANCH_LENGTH_FRACTION / sequence_length` to that threshold before message propagation. Two mechanisms implement the same floor:

- **Sparse**: `fn fix_branch_length()` [packages/treetime/src/hacks/fix_branch_length.rs#L9-L12](../../packages/treetime/src/hacks/fix_branch_length.rs#L9-L12) computes the floor from the sequence length at every call. Callers under `packages/treetime/src/partition/marginal/sparse/`: `backward.rs`, `forward.rs`, `transition_counts.rs`, `attach.rs`, and `walk/local.rs`
- **Dense and discrete**: the partition stores the floor in `DenseInputs::min_branch_length`. Dense partitions set it to `MIN_BRANCH_LENGTH_FRACTION / length` [packages/treetime/src/partition/marginal/dense/partition.rs#L56](../../packages/treetime/src/partition/marginal/dense/partition.rs#L56) [packages/treetime/src/partition/marginal/dense/partition.rs#L84](../../packages/treetime/src/partition/marginal/dense/partition.rs#L84), and `mugration` sets it to `MIN_BRANCH_LENGTH_FRACTION` [packages/treetime/src/mugration/pipeline.rs#L113-L119](../../packages/treetime/src/mugration/pipeline.rs#L113-L119). The passes apply it inline [packages/treetime/src/partition/marginal/shared/pass.rs#L225](../../packages/treetime/src/partition/marginal/shared/pass.rs#L225) [packages/treetime/src/partition/marginal/shared/pass.rs#L436](../../packages/treetime/src/partition/marginal/shared/pass.rs#L436), and `fn count_transitions_dense()` [packages/treetime/src/partition/marginal/shared/data.rs#L28](../../packages/treetime/src/partition/marginal/shared/data.rs#L28) applies it through `DenseInputs::effective_branch_length()` [packages/treetime/src/partition/marginal/shared/data.rs#L84-L86](../../packages/treetime/src/partition/marginal/shared/data.rs#L84-L86)

The name `fix_branch_length` does not reveal that it clamps, and the `hacks` namespace does not identify the owning algorithm. Mathematically, $e^{Q \cdot 0}=I$ is valid, so changing the clamp is a numerical and scientific decision rather than architecture cleanup.

> [!IMPORTANT]
> **Investigation required.** What happens at $t = 0$ without the floor. The `HACK` note in `fix_branch_length.rs` says that the floor avoids NaN. In the dense backward pass the code gives another result: the pass takes the logarithm of each child message [packages/treetime/src/partition/marginal/shared/pass.rs#L207-L210](../../packages/treetime/src/partition/marginal/shared/pass.rs#L207-L210), and when children with exact zeros disagree, every state is $\ln 0 = -\infty$. `fn softmax_with_log_norm_inplace()` [packages/treetime-utils/src/array/softmax_with_log_norm.rs](../../packages/treetime-utils/src/array/softmax_with_log_norm.rs) then returns a uniform profile and the log-norm $-\infty$, so the site is impossible and the log-likelihood is $-\infty$. Evidence to collect: the log-likelihood and the profiles of a dense and a sparse run on a tree with zero-length branches between different sequences, with the floor set to 0.

## Separable work

- Preserve behavior while giving the floor one owner beside marginal inference: a private operation whose name states the floor policy, used by the dense, discrete, and sparse passes. Delete the `hacks` module afterwards
- Decide clamping, exact-zero handling, or rejection only with parity and numerical validation (see the decision block above)

## Proposed implementation plan

Behavior-preserving part only; the clamp policy waits for the decision above.

1. Add one private operation beside marginal inference, for example `fn floor_branch_length(branch_length, min_branch_length)` in `packages/treetime/src/partition/marginal/shared/`, and a constructor of the floor from the sequence length (`MIN_BRANCH_LENGTH_FRACTION / length`). Check first that `MIN_BRANCH_LENGTH_FRACTION * one_mutation(n)` and `MIN_BRANCH_LENGTH_FRACTION / n` give the same `f64` for all `n` (`one_mutation()` in `packages/treetime/src/branch_lengths.rs`), and keep each path's formula if they differ in the last bit
2. Replace the sites: both inline uses in `shared/pass.rs`, `DenseInputs::effective_branch_length()` in `shared/data.rs`, and every caller of `fix_branch_length()`. Store the floor in the sparse partition the same way `DenseInputs::min_branch_length` stores it, so no pass computes it again
3. Delete `packages/treetime/src/hacks/` and its `mod` line in `packages/treetime/src/lib.rs`. The open question of its `HACK` note is the decision block of this issue
4. Tests: check the floor operation below, at, and above the floor. `test_ancestral_partitions_of_a_split_alignment_floor_zero_length_branches_at_the_alignment_length` in `packages/treetime/src/ancestral/__tests__/test_partition_plans.rs` already compares the dense and the sparse log-likelihood of zero-length branches with the closed form at the floor, and must pass unchanged
5. Validate: `just test-rs`, `just lint-rs`, and `just smoke` on a dataset with zero-length branches, because the change must not move any output
