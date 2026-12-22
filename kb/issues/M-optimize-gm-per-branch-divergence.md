# Optimize per-branch lengths diverge from v0 fixture beyond 10% relative tolerance

## Problem

The optimize golden-master fixture `packages/treetime/src/optimize/__tests__/__fixtures__/gm_optimize_outputs.json` records a per-branch `final_branch_lengths` map captured from v0 on the same tree, alignment, GTR model, and damping schedule. The summed branch length matched v0 within 5% (asserted by `test_gm_optimize`), but a per-branch comparison after skipping branches v0 estimated near zero (`expected_bl < 1e-5`) exceeded 10% relative tolerance on individual non-zero branches. Example on `flu_h3n2_20_jc69_damped`, the only case of the per-branch test: v1 reported `0.00494` on a branch where v0 reports `0.00071` (a factor of 7 disagreement on a branch larger than the `prune_short_branches` threshold).

## Evidence

`test_gm_optimize_per_branch` in [`packages/treetime/src/optimize/__tests__/test_gm_optimize.rs#L50-L91`](../../packages/treetime/src/optimize/__tests__/test_gm_optimize.rs#L50-L91) is `#[ignore]`'d with this issue path in the ignore reason. It runs Brent with `IndelPolicy::Include`. `./dev/docker/run just test-rs --run-ignored only test_gm_optimize_per_branch` checks for the divergence. The test stops at the first divergent branch, so the full list of divergent branches is not known. CI checks only the summed length within 5% (`test_gm_optimize`, [`packages/treetime/src/optimize/__tests__/test_gm_optimize.rs#L23-L48`](../../packages/treetime/src/optimize/__tests__/test_gm_optimize.rs#L23-L48)).

## Likely contributors

1. Topology cleanup criterion. v0's `prune_short_branches` collapses any internal branch with `bl < 0.1 * one_mutation && prob_t(parent, child, 0) > 0.1`. The v0 probability test skips gapped pairs by default ([packages/legacy/treetime/treetime/gtr.py#L751](../../packages/legacy/treetime/treetime/gtr.py#L751)). The fixture calls `optimize_tree_marginal()` directly and skips this pruning ([gm_optimize_capture#L51-L61](../../packages/treetime/src/optimize/__tests__/__fixtures__/gm_optimize_capture#L51-L61)). v1 applies a different rule after the loop (`fn collapse_short_internal_edges()` in [packages/treetime/src/optimize/topology/collapse.rs](../../packages/treetime/src/optimize/topology/collapse.rs)): it collapses internal edges shorter than 0.1/L only when every partition reports zero substitutions and no indels. The test looks up each branch by node name before it skips near-zero lengths, so a collapsed node can stop the comparison.

2. Indel term. The per-branch test runs with `IndelPolicy::Include`, so v1 adds a Poisson indel term to each per-edge objective. `IndelPolicy::edge_indels()` returns `EdgeIndels` with one indel rate per alignment, estimated once at the start of `fn run_optimize_loop()` ([packages/treetime/src/optimize/run_loop.rs#L50](../../packages/treetime/src/optimize/run_loop.rs#L50)); the loop recounts the indel events per iteration but keeps the rates. v0 has no indel term, so indel-bearing edges get a different objective.
3. Damping schedule application order. In this fixture, v0 and v1 both apply `bl = bl_new * (1 - damping^(i+1)) + bl_old * damping^(i+1)`, but v1 restores zeros for internal zero-optimal edges after damping (see `prune_and_merge_in_loop`), while the v0 fixture keeps the damped lengths. Different cleanup ordering can leave different mass distributions per branch even when the sum agrees.

> [!IMPORTANT]
> **Investigation required.** The per-branch divergence needs a new measurement with the current post-loop collapse. The test uses dense reconstruction and `TopologyOps::default()` without regrafting. Run `test_gm_optimize_per_branch` again, list every divergent branch, and check which of the contributors above remain.

## Impact

Agreement within 5% on the total does not establish agreement on individual branches. The per-branch disagreement matters for downstream consumers that read individual branch lengths (e.g., comparison runs against v0, ancestral-state visualizations that color edges by length, or downstream timetree inputs that consume the optimized tree).

## Approach

Measure the divergence again with the post-loop collapse in place. If branches still differ, trace them to one of the remaining contributors (indel term, cleanup order, or initialization and stopping thresholds: the v1 test overwrites input lengths and uses `dp = 0.1`, whereas the v0 capture starts from the tree and sets `LHtol = 1e-4`). Re-deriving the GM fixture from v1 itself would turn the v0 oracle into a snapshot and needs an approved entry in `decisions/`.

## Cross-references

- [kb/decisions/command-prune-standalone.md](../decisions/command-prune-standalone.md) (v1 prune as a standalone command, not in the optimize loop)
- [`packages/treetime/src/optimize/topology/collapse.rs`](../../packages/treetime/src/optimize/topology/collapse.rs) (shared `collapse_edge()`)
- `fn find_zero_optimal_internal_edges()` [packages/treetime/src/optimize/run_loop.rs#L453-L467](../../packages/treetime/src/optimize/run_loop.rs#L453-L467)
- `fn prune_and_merge_in_loop()` [packages/treetime/src/optimize/run_loop.rs#L469-L523](../../packages/treetime/src/optimize/run_loop.rs#L469-L523)
- `def prune_short_branches()` [packages/legacy/treetime/treetime/treeanc.py#L1475-L1495](../../packages/legacy/treetime/treetime/treeanc.py#L1475-L1495)
