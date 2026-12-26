# Dense optimize reports a second indel log likelihood of negative infinity

On the Ebola and Lassa reference trees, dense optimization recorded two
whole-tree evaluations in the final phase. The second had finite sequence
log likelihood but `-inf` for both the indel term and the total. The trace
alone does not establish which evaluation supplied the output tree.

| Dataset | First indel log LH | Second indel log LH | Second sequence log LH |
| --- | ---: | ---: | ---: |
| Ebola/362 | −1077.671 | −∞ | −36318.194 |
| Lassa/L/500 | −5425.371 | −∞ | −405420.387 |

The traces matched byte for byte between `cd4d00a83` and the working tree
before the block iterator fix. The subsequent benchmark at `5a4bec45f`
compared output files only. Recheck the trace on current HEAD.

## Reproduction

Run from the repository root with a release build.

```sh
target/release/treetime optimize --config data/ebola/362/optimize.yaml --representation dense --output-tracelog /tmp/ebola-dense.tsv
target/release/treetime optimize --config data/lassa/L/500/optimize.yaml --representation dense --output-tracelog /tmp/lassa-dense.tsv
```

## Investigation and closure

Start at [compute_iteration](../../packages/treetime/src/optimize/run_loop.rs).
Identify the first nonfinite edge term after the indel recount and record its
event count, rate and branch length. Check whether an edge with events has
zero length. Trace which lengths the optimizer retains and whether the
second evaluation ends fitting prematurely.

Close when both traces are explained and the returned trees have finite,
consistent scores. If the second evaluation is an expected rejected proposal,
document the rejection and verify that it preserves the valid fit. Otherwise
fix the cause and cover it with a minimal regression case.
