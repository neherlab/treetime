# `infer_dense()` stub always returns false

> [!IMPORTANT]
> **Decision required.** The two fix options under "Fix" lead to different code: implement a selection heuristic, or remove the shared selector and state the default where each pipeline resolves its representation. [kb/decisions/sequence-representation-dense-sparse.md](../decisions/sequence-representation-dense-sparse.md) describes the sparse default but specifies no threshold. A third option, until sparse and dense agree, is to select dense for small inputs, where its memory cost is low.

`fn infer_dense()` [packages/treetime/src/partition/algo/infer_dense.rs#L1-L7](../../packages/treetime/src/partition/algo/infer_dense.rs#L1-L7) is the shared dense-vs-sparse selector, but the function always returns `false`. `fn Representation::resolve()` uses it as the default for `--representation auto`, and the `ancestral`, `optimize`, and `timetree` pipelines call `Representation::resolve()`.

## Impact

`--representation auto` always selects sparse mode. On long-branch datasets where dense representation would be more appropriate, users must explicitly pass `--representation dense`. Sparse mode is the default for marginal reconstruction, so the differences between sparse and dense results in [H-timetree-sparse-dense-node-times-differ.md](H-timetree-sparse-dense-node-times-differ.md) and [H-ancestral-sparse-dense-internal-residues-diverge.md](H-ancestral-sparse-dense-internal-residues-diverge.md) can affect runs with `--representation auto`.

## Root cause

The heuristic for automatic selection has not been implemented.

## Fix

Implement a heuristic based on branch lengths, sequence length, or both. Alternatively, remove the shared abstraction and make the default explicit at each command until a real heuristic exists.

## Locations

- Stub: `fn infer_dense()` [packages/treetime/src/partition/algo/infer_dense.rs#L1-L7](../../packages/treetime/src/partition/algo/infer_dense.rs#L1-L7)
- Selector: `fn Representation::resolve()` [packages/treetime/src/partition/create.rs#L267-L273](../../packages/treetime/src/partition/create.rs#L267-L273)
- Consumers:
  - ancestral, nucleotide [packages/treetime/src/ancestral/plan.rs#L49](../../packages/treetime/src/ancestral/plan.rs#L49)
  - ancestral, amino acid [packages/treetime/src/ancestral/aa.rs#L36](../../packages/treetime/src/ancestral/aa.rs#L36)
  - optimize [packages/treetime/src/optimize/pipeline.rs#L291](../../packages/treetime/src/optimize/pipeline.rs#L291)
  - timetree [packages/treetime/src/timetree/pipeline.rs#L464](../../packages/treetime/src/timetree/pipeline.rs#L464)

## Related decisions

- [kb/decisions/sequence-representation-dense-sparse.md](../decisions/sequence-representation-dense-sparse.md)

## Proposed implementation plan

The plan depends on the open decision above; one short plan per option. The unset representation case checks the sparse default in `packages/treetime/src/ancestral/__tests__/test_plan.rs`.

- **Option A, heuristic**: give `fn infer_dense()` the inputs it needs (sequence length per partition, the branch lengths of the input tree, or a Fitch mutation count per branch) and return dense when the expected mutations per branch relative to the sequence length exceed a threshold. The threshold is a scientific default and needs user approval and an update of `kb/decisions/sequence-representation-dense-sparse.md`. Change `fn Representation::resolve()` to take these inputs and update all callers, including the dense checks in `packages/treetime/src/optimize/pipeline.rs` at lines 42 and 249. Tests: extend the `rstest` table in `packages/treetime/src/ancestral/__tests__/test_plan.rs` with trees just below, at, and above the threshold; oracle: the hand calculation of the criterion from the approved threshold
- **Option B, remove the selector**: delete `infer_dense.rs` and its declaration in `packages/treetime/src/partition/algo/mod.rs`, replace `Option<bool>` with the `Representation` enum in the CLI params (default `Sparse` through `#[default]`), drop `auto` from `--representation`, and update the consumers and `test_plan.rs`. Run `just gen` for the schemas
- **Option C, dense for small inputs**: as option A, with the criterion "number of sites times number of nodes below a limit"; the limit needs approval like the threshold of option A

Validate with `just lint-rs`, `just test-rs`, `just generated-check` when CLI arguments change, and `just smoke` because the default representation changes outputs.
