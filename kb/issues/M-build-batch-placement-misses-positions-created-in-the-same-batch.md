# Batch placement misses positions created in the same batch

The `native-parsimony` tree builder places the samples of one batch against the tree as it was before the batch. A sample does not see a cheaper position that an earlier sample of the same batch creates, so the placed tree can have a higher parsimony score than the same placement one sample at a time. The documentation of `batch_size` promises more: "A sample whose position changed while its batch joined the tree is placed again" ([packages/treetime/src/build/params.rs#L29-L32](../../packages/treetime/src/build/params.rs#L29-L32)).

[kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md#methods) and [docs/en/guide/commands.md#L46](../../docs/en/guide/commands.md#L46) describe one-at-a-time placement. The default batch size is 64 ([packages/treetime/src/build/params.rs#L99-L103](../../packages/treetime/src/build/params.rs#L99-L103)).

## Reproduction

`aln.fasta`:

```text
>s1
CAAA
>s2
CAAA
>s3
AAAA
>s4
CCCA
>s5
ACCA
>s6
AAAA
>s7
AAAA
```

`treetime build --alignment aln.fasta --tree-builder native-parsimony --output-tree-nwk tree.nwk` with the `native-parsimony` settings `order: input`, `batch_size: 2`, `spr_rounds: 0`, and `fitch_refresh: false`:

- `batch_size: 2` gives the parsimony score 5 and the tree `((s1:0,s2:0,s4:0.5)NODE_0000001:0.25,s3:0,s5:0.5,s6:0,s7:0)NODE_0000000;`, with s5 on the root. The log reports 2 samples placed again within their batch
- `batch_size: 1` gives the parsimony score 4 and the tree `((s1:0,s2:0,(s4:0,s5:0.25)NODE_0000002:0.5)NODE_0000001:0.25,s3:0,s6:0,s7:0)NODE_0000000;`, with s4 and s5 as sisters

s4 and s5 are in the same batch. A Fitch count on the two trees confirms the scores 5 and 4.

## Location

`fn place_samples()` ([packages/treetime/src/build/pipeline.rs#L125-L176](../../packages/treetime/src/build/pipeline.rs#L125-L176)) computes the placements of a batch in parallel against the tree before the batch. While it inserts them, it places a sample again only when `is_stale()` reports that an earlier insertion of the batch touched the computed target.

> [!IMPORTANT]
> **Investigation required.** The path of s5 in the reproduction is not traced. Confirm that its computed target stays untouched by the insertion of s4, so that the stale check keeps the old placement, before choosing the fix.

## Effect

The default refinement (10 SPR rounds) can repair the tree. With the refinement off (`spr_rounds: 0`), the returned tree is suboptimal.

## Fix direction

> [!IMPORTANT]
> **Decision required.** The code and the documentation of `batch_size` disagree. Options: let a sample see the positions that earlier samples of its batch create (the documented behavior), or state in the documentation that a sample is placed again only when its computed target changed. Evidence: the reproduction above; the cost of each option is not measured.

## Validation

If placement must see new positions, add the reproduction as a case of the build tests (`packages/treetime/src/build/__tests__/test_build.rs`), with the parsimony score 4 of the one-by-one placement as the oracle, and show that it fails on the current code.
